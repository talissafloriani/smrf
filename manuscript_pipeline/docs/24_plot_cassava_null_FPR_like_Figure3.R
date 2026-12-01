## ============================================================
## Cassava MAF005plus null scenario
## FPR comparison: LMM/GEMMA vs SMRF
## Style matched to uploaded Figure 3
## Error bars = exact Clopper-Pearson 95% CI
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

smrf_summary_file <- file.path(
  project_root,
  "cassava_project/results/cassava_MAF005plus_null_no_QTN/null_FPR_Alex/null_FPR_summary.csv"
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

clopper_pearson_ci <- function(successes, total) {
  binom.test(successes, total, conf.level = 0.95)$conf.int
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
    stop("Could not identify p-value column in: ", f)
  }

  p <- suppressWarnings(as.numeric(dt[[p_col]]))
  p <- p[is.finite(p) & p > 0 & p <= 1]

  bonf <- alpha / length(p)

  data.table(
    Method = "LMM",
    replicate = extract_rep(f),
    n_markers = length(p),
    bonferroni_threshold = bonf,
    min_p = min(p, na.rm = TRUE),
    n_significant = sum(p <= bonf, na.rm = TRUE),
    has_false_positive = any(p <= bonf, na.rm = TRUE)
  )
}), fill = TRUE)

setorder(lmm_by_rep, replicate)

missing_lmm <- setdiff(1:100, lmm_by_rep$replicate)
if (length(missing_lmm) > 0) {
  warning("Missing LMM reps: ", paste(missing_lmm, collapse = ", "))
}

lmm_success <- sum(lmm_by_rep$has_false_positive, na.rm = TRUE)
lmm_total <- nrow(lmm_by_rep)
lmm_ci <- clopper_pearson_ci(lmm_success, lmm_total)

lmm_summary <- data.table(
  Method = "LMM",
  n_replicates = lmm_total,
  n_false_positive_reps = lmm_success,
  fpr = lmm_success / lmm_total,
  lower = lmm_ci[1],
  upper = lmm_ci[2]
)

## ============================================================
## SMRF null FPR
## ============================================================

if (!file.exists(smrf_summary_file)) {
  stop("SMRF null summary file not found: ", smrf_summary_file)
}

smrf_raw <- fread(smrf_summary_file)

nms <- names(smrf_raw)

fpr_col <- choose_col(
  nms,
  c("false_positive_rate", "fpr", "empirical_fpr", "type_i_error", "type_i_error_rate")
)

n_col <- choose_col(
  nms,
  c("n_replicates", "n_reps", "total_replicates", "n_total", "total")
)

fp_col <- choose_col(
  nms,
  c("n_replicates_with_fp", "n_fp", "fp_count", "n_false_positive", "n_reject", "n_significant")
)

if (is.na(fpr_col)) {
  stop("Could not identify SMRF FPR column. Columns are: ", paste(nms, collapse = ", "))
}

smrf_fpr <- as.numeric(smrf_raw[[fpr_col]][1])

if (!is.na(n_col)) {
  smrf_total <- as.integer(smrf_raw[[n_col]][1])
} else {
  smrf_total <- 100L
}

if (!is.na(fp_col)) {
  smrf_success <- as.integer(smrf_raw[[fp_col]][1])
} else {
  smrf_success <- as.integer(round(smrf_fpr * smrf_total))
}

smrf_ci <- clopper_pearson_ci(smrf_success, smrf_total)

smrf_summary <- data.table(
  Method = "SMRF",
  n_replicates = smrf_total,
  n_false_positive_reps = smrf_success,
  fpr = smrf_fpr,
  lower = smrf_ci[1],
  upper = smrf_ci[2]
)

## ============================================================
## Combined table
## ============================================================

plot_dt <- rbind(lmm_summary, smrf_summary, fill = TRUE)

plot_dt[, Method := factor(Method, levels = c("LMM", "SMRF"))]

plot_dt[, `:=`(
  fpr_percent = 100 * fpr,
  lower_percent = 100 * lower,
  upper_percent = 100 * upper,
  label = sprintf("%.1f%%", 100 * fpr)
)]

fwrite(lmm_by_rep, file.path(out_dir, "cassava_null_lmm_by_replicate.csv"))
fwrite(plot_dt, file.path(out_dir, "cassava_null_FPR_SMRF_vs_LMM_Figure3_style_summary.csv"))

## ============================================================
## Figure 3 style plot
## ============================================================

p <- ggplot(plot_dt, aes(x = Method, y = fpr_percent, fill = Method)) +
  geom_col(
    width = 0.65,
    color = "black",
    linewidth = 0.35
  ) +
  geom_errorbar(
    aes(ymin = lower_percent, ymax = upper_percent),
    width = 0.16,
    linewidth = 0.55,
    color = "black"
  ) +
  geom_hline(
    yintercept = 5,
    linetype = "dashed",
    linewidth = 0.55,
    color = "grey35"
  ) +
  annotate(
    "text",
    x = 2.23,
    y = 5.25,
    label = expression(alpha == 0.05),
    hjust = 0,
    vjust = 0,
    size = 3.3,
    color = "grey25"
  ) +
  geom_text(
    aes(y = upper_percent + 0.65, label = label),
    fontface = "bold",
    size = 3.8
  ) +
  scale_fill_manual(
    values = c(
      "LMM" = "#F15A24",
      "SMRF" = "#0B83BD"
    )
  ) +
  scale_y_continuous(
    limits = c(0, 16),
    breaks = c(0, 5, 10, 15),
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    x = NULL,
    y = "False-positive rate (%)"
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "none",
    axis.line = element_line(color = "black", linewidth = 0.65),
    axis.text = element_text(color = "black"),
    axis.text.x = element_text(size = 11),
    axis.title.y = element_text(size = 11),
    panel.grid.major.y = element_line(color = "grey88", linewidth = 0.4),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    plot.margin = margin(12, 16, 10, 10)
  )

ggsave(
  file.path(out_dir, "cassava_null_FPR_SMRF_vs_LMM_Figure3_style.png"),
  p,
  width = 5.0,
  height = 5.0,
  dpi = 600
)

ggsave(
  file.path(out_dir, "cassava_null_FPR_SMRF_vs_LMM_Figure3_style.pdf"),
  p,
  width = 5.0,
  height = 5.0
)

cat("\n===== Figure 3 style null FPR summary =====\n")
print(plot_dt)

cat("\nOutput directory:\n")
cat(out_dir, "\n")
