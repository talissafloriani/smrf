## ============================================================
## Cassava MAF005plus null scenario
## FPR comparison: LMM/GEMMA vs SMRF
## ============================================================

.libPaths(c("~/smrf_project/Rlibs", .libPaths()))

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

alpha <- 0.05

project_root <- "/u/talissa2/smrf_project"

lmm_assoc_dir <- file.path(
  project_root,
  "gemma_runs/cassava/output_MAF005plus_null/cassava_MAF005plus_null_no_QTN"
)

smrf_null_dir <- file.path(
  project_root,
  "cassava_project/results/cassava_MAF005plus_null_no_QTN/null_FPR_Alex"
)

out_dir <- file.path(
  project_root,
  "cassava_project/results/cassava_MAF005plus_null_no_QTN/null_FPR_LMM_vs_SMRF"
)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

choose_col <- function(nms, candidates) {
  low <- tolower(nms)
  for (candidate in candidates) {
    hit <- which(low == tolower(candidate))
    if (length(hit) > 0) return(nms[hit[1]])
  }
  NA_character_
}

extract_rep <- function(x) {
  as.integer(sub(".*rep_([0-9]+)\\.assoc\\.txt$", "\\1", basename(x)))
}

get_binom_ci <- function(successes, total) {
  if (!is.finite(total) || total <= 0) {
    return(c(NA_real_, NA_real_))
  }
  binom.test(successes, total)$conf.int
}

## ============================================================
## LMM/GEMMA null FPR
## ============================================================

assoc_files <- list.files(
  lmm_assoc_dir,
  pattern = "cassava_MAF005plus_null_no_QTN_rep_[0-9]+\\.assoc\\.txt$",
  full.names = TRUE
)

if (length(assoc_files) == 0) {
  stop("No LMM/GEMMA assoc files found in: ", lmm_assoc_dir)
}

lmm_by_rep <- rbindlist(lapply(assoc_files, function(f) {
  dt <- fread(f)

  p_col <- choose_col(names(dt), c("p_wald", "p_lrt", "p_score", "p"))

  if (is.na(p_col)) {
    stop("Could not identify P-value column in: ", f)
  }

  p <- suppressWarnings(as.numeric(dt[[p_col]]))
  p <- p[is.finite(p) & p > 0 & p <= 1]

  bonf_threshold <- alpha / length(p)

  data.table(
    method = "LMM/GEMMA",
    replicate = extract_rep(f),
    n_markers = length(p),
    bonferroni_threshold = bonf_threshold,
    min_p = min(p, na.rm = TRUE),
    n_significant = sum(p <= bonf_threshold, na.rm = TRUE),
    has_false_positive = any(p <= bonf_threshold, na.rm = TRUE),
    assoc_file = f
  )
}), fill = TRUE)

setorder(lmm_by_rep, replicate)

missing_lmm_reps <- setdiff(1:100, lmm_by_rep$replicate)

if (length(missing_lmm_reps) > 0) {
  warning(
    "Missing LMM/GEMMA null replicates: ",
    paste(missing_lmm_reps, collapse = ", ")
  )
}

lmm_success <- sum(lmm_by_rep$has_false_positive, na.rm = TRUE)
lmm_total <- nrow(lmm_by_rep)
lmm_fpr <- lmm_success / lmm_total
lmm_ci <- get_binom_ci(lmm_success, lmm_total)

lmm_summary <- data.table(
  method = "LMM/GEMMA",
  n_replicates = lmm_total,
  n_replicates_with_fp = lmm_success,
  false_positive_rate = lmm_fpr,
  lower = lmm_ci[1],
  upper = lmm_ci[2],
  mean_min_p = mean(lmm_by_rep$min_p, na.rm = TRUE),
  median_min_p = median(lmm_by_rep$min_p, na.rm = TRUE),
  mean_n_significant = mean(lmm_by_rep$n_significant, na.rm = TRUE)
)

## ============================================================
## SMRF null FPR
## ============================================================

summary_candidates <- list.files(
  smrf_null_dir,
  pattern = "summary.*\\.csv$|null_FPR_summary\\.csv$",
  full.names = TRUE,
  recursive = TRUE,
  ignore.case = TRUE
)

if (length(summary_candidates) == 0) {
  stop("Could not find SMRF null summary CSV in: ", smrf_null_dir)
}

smrf_summary_raw <- NULL
smrf_summary_file <- NA_character_

for (f in summary_candidates) {
  tmp <- tryCatch(fread(f), error = function(e) NULL)
  if (!is.null(tmp) && nrow(tmp) > 0) {
    smrf_summary_raw <- tmp
    smrf_summary_file <- f
    break
  }
}

if (is.null(smrf_summary_raw)) {
  stop("SMRF summary CSVs were found but could not be read.")
}

nms <- names(smrf_summary_raw)
low <- tolower(nms)

fpr_col <- choose_col(
  nms,
  c(
    "false_positive_rate",
    "fpr",
    "empirical_fpr",
    "type_i_error",
    "type_i_error_rate"
  )
)

n_col <- choose_col(
  nms,
  c(
    "n_replicates",
    "n_reps",
    "total_replicates",
    "n_total",
    "total"
  )
)

fp_col <- choose_col(
  nms,
  c(
    "n_replicates_with_fp",
    "n_fp",
    "fp_count",
    "n_false_positive",
    "n_reject",
    "n_significant"
  )
)

if (is.na(fpr_col)) {
  stop(
    "Could not identify SMRF FPR column in: ",
    smrf_summary_file,
    "\nColumns were:\n",
    paste(nms, collapse = ", ")
  )
}

if (is.na(n_col) && is.na(fp_col)) {
  stop(
    "Could not identify SMRF replicate-count columns in: ",
    smrf_summary_file,
    "\nColumns were:\n",
    paste(nms, collapse = ", ")
  )
}

smrf_fpr <- as.numeric(smrf_summary_raw[[fpr_col]][1])

if (!is.na(n_col)) {
  smrf_total <- as.integer(smrf_summary_raw[[n_col]][1])
} else {
  smrf_total <- 100L
}

if (!is.na(fp_col)) {
  smrf_success <- as.integer(smrf_summary_raw[[fp_col]][1])
} else {
  smrf_success <- as.integer(round(smrf_fpr * smrf_total))
}

smrf_ci <- get_binom_ci(smrf_success, smrf_total)

smrf_summary <- data.table(
  method = "SMRF",
  n_replicates = smrf_total,
  n_replicates_with_fp = smrf_success,
  false_positive_rate = smrf_fpr,
  lower = smrf_ci[1],
  upper = smrf_ci[2],
  mean_min_p = NA_real_,
  median_min_p = NA_real_,
  mean_n_significant = NA_real_
)

## ============================================================
## Combined summary and plot
## ============================================================

summary_dt <- rbind(smrf_summary, lmm_summary, fill = TRUE)

summary_dt[, method := factor(method, levels = c("LMM/GEMMA", "SMRF"))]
summary_dt[, label := sprintf(
  "%.1f%%\n%d/%d",
  100 * false_positive_rate,
  n_replicates_with_fp,
  n_replicates
)]

fwrite(lmm_by_rep, file.path(out_dir, "cassava_null_lmm_fpr_by_replicate.csv"))
fwrite(summary_dt, file.path(out_dir, "cassava_null_FPR_SMRF_vs_LMM_summary.csv"))

p <- ggplot(
  summary_dt,
  aes(x = method, y = false_positive_rate, fill = method)
) +
  geom_col(width = 0.62, color = "black", linewidth = 0.3) +
  geom_errorbar(
    aes(ymin = lower, ymax = upper),
    width = 0.14,
    linewidth = 0.55
  ) +
  geom_hline(
    yintercept = alpha,
    linetype = "dashed",
    linewidth = 0.55,
    color = "grey35"
  ) +
  annotate(
    "text",
    x = 2.42,
    y = alpha,
    label = "Nominal 5%",
    hjust = 1,
    vjust = -0.5,
    size = 3.4,
    color = "grey25"
  ) +
  geom_text(
    aes(label = label, y = pmin(upper + 0.012, 0.195)),
    fontface = "bold",
    size = 3.7,
    lineheight = 0.92
  ) +
  scale_y_continuous(
    limits = c(0, 0.20),
    breaks = seq(0, 0.20, by = 0.025),
    labels = function(x) paste0(round(100 * x, 1), "%"),
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    title = "Empirical false-positive rate under the null",
    subtitle = "Cassava MAF005plus null no-QTN scenario",
    x = NULL,
    y = "Replicates with at least one false positive"
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "none",
    axis.line = element_line(color = "black", linewidth = 0.55),
    axis.text = element_text(color = "black"),
    axis.text.x = element_text(face = "bold", size = 11),
    axis.title.y = element_text(face = "bold"),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 15),
    plot.subtitle = element_text(hjust = 0.5, color = "grey30")
  )

ggsave(
  file.path(out_dir, "cassava_null_FPR_SMRF_vs_LMM.png"),
  p,
  width = 6.8,
  height = 5.2,
  dpi = 600
)

ggsave(
  file.path(out_dir, "cassava_null_FPR_SMRF_vs_LMM.pdf"),
  p,
  width = 6.8,
  height = 5.2
)

cat("\n===== Null FPR comparison summary =====\n")
print(summary_dt)

cat("\nSMRF summary file used:\n")
cat(smrf_summary_file, "\n")

cat("\nOutput directory:\n")
cat(out_dir, "\n")
