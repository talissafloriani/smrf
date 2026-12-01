## ============================================================
## Fix cassava combined ADE:
## - Null distribution in same format as previous SMRF null plots
## - TP barplot in same 6-bar format as previous detection plots
## ============================================================

.libPaths(c("~/smrf_project/Rlibs", .libPaths()))

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

alpha <- 0.05
window_bp <- 1000000L
plot_dpi <- 600

project_root <- "/u/talissa2/smrf_project"

scenario_title <- "Cassava combined ADE scenario"
scenario_id <- "cassava_combined_ADE"

smrf_dir <- "/scratch/talissa2/smrf_project_offload/cassava_project/results/cassava_combined_ADE"
gemma_dir <- "/scratch/talissa2/smrf_project_offload/gemma_runs/cassava/output/cassava_combined_ADE"
qtn_dir <- file.path(project_root, "cassava_project/simulation/cassava_combined_ADE")

out_dir <- file.path(
  project_root,
  "cassava_project/results/cassava_combined_ADE_4plots"
)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

## Cassava colors consistent with earlier plots
col_gemma_window <- "#E79AA2"
col_gemma_exact  <- "#F7D0D5"
col_smrf_window  <- "#8FC9DA"
col_smrf_exact   <- "#5599AA"
col_smrf_sig_w   <- "#B8DDEA"
col_smrf_sig_e   <- "#78B4C6"
col_null_light   <- "#9FD3E4"
col_null_dark    <- "#56B9CC"
col_obs          <- "#CC1E8A"

bar_colors <- c(
  "GEMMA\nWindow\nSig." = col_gemma_window,
  "GEMMA\nExact\nSig."  = col_gemma_exact,
  "SMRF\nWindow\nLoc."  = col_smrf_window,
  "SMRF\nExact\nLoc."   = col_smrf_exact,
  "SMRF\nWindow\nSig."  = col_smrf_sig_w,
  "SMRF\nExact\nSig."   = col_smrf_sig_e
)

## ============================================================
## Helpers
## ============================================================

choose_col <- function(nms, candidates) {
  low <- tolower(nms)
  for (candidate in candidates) {
    hit <- which(low == tolower(candidate))
    if (length(hit) > 0) return(nms[hit[1]])
  }
  NA_character_
}

extract_rep_id <- function(path) {
  x <- normalizePath(path, winslash = "/", mustWork = FALSE)

  patterns <- c(
    ".*/rep_0*([0-9]+)/.*",
    ".*_rep_0*([0-9]+)\\.assoc\\.txt$",
    ".*Rep0*([0-9]+).*",
    ".*rep0*([0-9]+).*"
  )

  for (pat in patterns) {
    out <- sub(pat, "\\1", x, ignore.case = TRUE)
    if (!identical(out, x)) return(suppressWarnings(as.integer(out)))
  }

  NA_integer_
}

parse_marker_id <- function(marker_vector) {
  marker_vector <- as.character(marker_vector)

  chr <- rep(NA_character_, length(marker_vector))
  pos <- rep(NA_real_, length(marker_vector))

  idx_s <- grepl("^S[0-9]+_[0-9]+$", marker_vector, ignore.case = TRUE)
  idx_cassava <- grepl("^cassava_[0-9]+_[0-9]+$", marker_vector, ignore.case = TRUE)

  if (any(idx_s)) {
    chr[idx_s] <- sub("^S([0-9]+)_[0-9]+$", "\\1", marker_vector[idx_s], ignore.case = TRUE)
    pos[idx_s] <- as.numeric(sub("^S[0-9]+_([0-9]+)$", "\\1", marker_vector[idx_s], ignore.case = TRUE))
  }

  if (any(idx_cassava)) {
    chr[idx_cassava] <- sub("^cassava_([0-9]+)_[0-9]+$", "\\1", marker_vector[idx_cassava], ignore.case = TRUE)
    pos[idx_cassava] <- as.numeric(sub("^cassava_[0-9]+_([0-9]+)$", "\\1", marker_vector[idx_cassava], ignore.case = TRUE))
  }

  data.table(SNP = marker_vector, Chromosome = chr, Position = pos)
}

get_binom_ci_percent <- function(successes, total) {
  if (!is.finite(total) || total <= 0) return(c(NA_real_, NA_real_))
  100 * binom.test(successes, total)$conf.int
}

detect_exact_qtns <- function(hits, qtn_dt) {
  out <- copy(qtn_dt)

  if (is.null(hits) || nrow(hits) == 0) {
    out[, detected := FALSE]
    return(out)
  }

  hits[, Chromosome := as.character(Chromosome)]
  hits[, Position := as.numeric(Position)]

  out[, detected := vapply(seq_len(.N), function(i) {
    any(
      hits$Chromosome == as.character(out$Chromosome[i]) &
        hits$Position == as.numeric(out$Position[i]),
      na.rm = TRUE
    )
  }, logical(1))]

  out
}

detect_window_qtns <- function(hits, qtn_dt, window_bp = 1000000L) {
  out <- copy(qtn_dt)

  if (is.null(hits) || nrow(hits) == 0) {
    out[, detected := FALSE]
    return(out)
  }

  hits[, Chromosome := as.character(Chromosome)]
  hits[, Position := as.numeric(Position)]

  out[, detected := vapply(seq_len(.N), function(i) {
    any(
      hits$Chromosome == as.character(out$Chromosome[i]) &
        abs(hits$Position - as.numeric(out$Position[i])) <= window_bp,
      na.rm = TRUE
    )
  }, logical(1))]

  out
}

## ============================================================
## QTN table
## ============================================================

read_qtn_file <- function(file, architecture) {
  dt <- fread(file)

  snp_col <- choose_col(names(dt), c("snp", "marker"))
  chr_col <- choose_col(names(dt), c("chr", "chromosome"))
  pos_col <- choose_col(names(dt), c("pos", "position"))

  if (is.na(snp_col) || is.na(chr_col) || is.na(pos_col)) {
    stop("Could not identify QTN columns in: ", file)
  }

  out <- data.table(
    architecture = architecture,
    SNP = as.character(dt[[snp_col]]),
    Chromosome = as.character(dt[[chr_col]]),
    Position = as.numeric(dt[[pos_col]])
  )

  out <- unique(out[!is.na(Chromosome) & is.finite(Position)])
  out
}

qtn_dt <- rbindlist(list(
  read_qtn_file(file.path(qtn_dir, "Additive_Selected_QTNs.txt"), "Additive"),
  read_qtn_file(file.path(qtn_dir, "Dominance_Selected_QTNs.txt"), "Dominance"),
  read_qtn_file(file.path(qtn_dir, "Epistatic_Selected_QTNs.txt"), "Epistatic")
), fill = TRUE)

qtn_dt <- unique(qtn_dt, by = c("Chromosome", "Position"))
qtn_dt[, qtn_label := paste0("QTN ", seq_len(.N))]

n_qtn <- nrow(qtn_dt)

cat("QTN positions used:", n_qtn, "\n")

## ============================================================
## File indices
## ============================================================

smrf_index <- data.table(
  fi_file = list.files(
    smrf_dir,
    pattern = "^feature_importance.*\\.csv$",
    recursive = TRUE,
    full.names = TRUE
  )
)

smrf_index[, replicate := vapply(fi_file, extract_rep_id, integer(1))]
smrf_index <- smrf_index[!is.na(replicate)]
setorder(smrf_index, replicate)
smrf_index <- unique(smrf_index, by = "replicate")

gemma_index <- data.table(
  assoc_file = list.files(
    gemma_dir,
    pattern = "\\.assoc\\.txt$",
    recursive = TRUE,
    full.names = TRUE
  )
)

gemma_index[, replicate := vapply(assoc_file, extract_rep_id, integer(1))]
gemma_index <- gemma_index[!is.na(replicate)]
setorder(gemma_index, replicate)
gemma_index <- unique(gemma_index, by = "replicate")

common_reps <- intersect(smrf_index$replicate, gemma_index$replicate)

smrf_index <- smrf_index[replicate %in% common_reps]
gemma_index <- gemma_index[replicate %in% common_reps]

cat("SMRF reps:", nrow(smrf_index), "\n")
cat("GEMMA reps:", nrow(gemma_index), "\n")
cat("Common reps:", length(common_reps), "\n")

if (length(common_reps) == 0) stop("No common SMRF/GEMMA replicates found.")

## ============================================================
## Loaders
## ============================================================

load_smrf_fi <- function(fi_file) {
  raw <- fread(fi_file)

  snp_col <- choose_col(names(raw), c("SNP", "marker", "rs", "rs#", "snp_id"))
  fi_col <- choose_col(names(raw), c("Importance", "feature_importance", "FI", "importance"))

  if (is.na(snp_col)) stop("Could not identify SNP column in ", fi_file)

  if (is.na(fi_col)) {
    numeric_cols <- names(raw)[vapply(raw, is.numeric, logical(1))]
    if (length(numeric_cols) == 0) stop("Could not identify FI column in ", fi_file)
    fi_col <- numeric_cols[1]
  }

  dt <- data.table(
    SNP = as.character(raw[[snp_col]]),
    FI_raw = as.numeric(raw[[fi_col]])
  )

  dt[is.na(FI_raw), FI_raw := 0]

  coords <- parse_marker_id(dt$SNP)
  dt[, `:=`(
    Chromosome = coords$Chromosome,
    Position = coords$Position
  )]

  dt <- dt[!is.na(Chromosome) & is.finite(Position)]

  max_raw <- max(dt$FI_raw, na.rm = TRUE)

  if (is.finite(max_raw) && max_raw > 1.5) {
    dt[, FI := FI_raw / 100]
  } else {
    dt[, FI := FI_raw]
  }

  dt
}

load_gemma_assoc <- function(assoc_file) {
  raw <- fread(assoc_file)

  chr_col <- choose_col(names(raw), c("chr", "chrom", "chromosome"))
  snp_col <- choose_col(names(raw), c("rs", "snp", "marker", "rs#"))
  pos_col <- choose_col(names(raw), c("ps", "pos", "position", "bp"))
  p_col <- choose_col(names(raw), c("p_wald", "p_lrt", "p_score", "p"))

  if (is.na(chr_col) || is.na(snp_col) || is.na(pos_col) || is.na(p_col)) {
    print(names(raw))
    stop("Could not identify GEMMA columns in ", assoc_file)
  }

  dt <- data.table(
    SNP = as.character(raw[[snp_col]]),
    Chromosome = as.character(raw[[chr_col]]),
    Position = as.numeric(raw[[pos_col]]),
    P = as.numeric(raw[[p_col]])
  )

  dt[, Chromosome := gsub("^chr", "", Chromosome, ignore.case = TRUE)]
  dt[, Chromosome := gsub("^S", "", Chromosome, ignore.case = TRUE)]
  dt <- dt[!is.na(Chromosome) & is.finite(Position) & is.finite(P) & P > 0 & P <= 1]

  dt
}

## ============================================================
## Plot 3: SMRF empirical null distribution
## Format matched to previous null plot
## Uses rep_001 because permutations are available only for rep_001
## ============================================================

pick_perm_stat_col <- function(dt) {
  nms <- names(dt)

  preferred <- nms[
    grepl("^T_perm$|T_perm|perm.*stat|stat.*perm|test.*stat|statistic", nms, ignore.case = TRUE)
  ]

  preferred <- preferred[vapply(dt[, ..preferred], is.numeric, logical(1))]

  if (length(preferred) > 0) return(preferred[1])

  numeric_cols <- nms[vapply(dt, is.numeric, logical(1))]
  numeric_cols <- numeric_cols[
    !grepl("perm_id|permutation|iter|iteration|rep|replicate|seed|id$", numeric_cols, ignore.case = TRUE)
  ]

  if (length(numeric_cols) > 0) return(numeric_cols[1])

  stop("No usable numeric statistic column in perm_distribution.csv")
}

pick_observed_stat <- function(perm_sum) {
  nms <- names(perm_sum)

  preferred <- nms[
    grepl("^T_obs$|T_obs|observed|obs.*stat|stat.*obs|test.*stat|statistic", nms, ignore.case = TRUE)
  ]

  preferred <- preferred[vapply(perm_sum[, ..preferred], is.numeric, logical(1))]
  preferred <- preferred[
    !grepl("p_value|pval|empirical|perm|nperm|B$|replicate|seed|id$", preferred, ignore.case = TRUE)
  ]

  if (length(preferred) > 0) {
    return(list(value = as.numeric(perm_sum[[preferred[1]]][1]), col = preferred[1]))
  }

  stop("Could not identify observed statistic in perm_summary.csv")
}

perm_rep <- 1L
perm_rep_label <- sprintf("%03d", perm_rep)

perm_dist_file <- file.path(smrf_dir, sprintf("rep_%03d", perm_rep), "perm_distribution.csv")
perm_summary_file <- file.path(smrf_dir, sprintf("rep_%03d", perm_rep), "perm_summary.csv")

if (!file.exists(perm_dist_file)) stop("Missing perm_distribution.csv: ", perm_dist_file)
if (!file.exists(perm_summary_file)) stop("Missing perm_summary.csv: ", perm_summary_file)

perm_dt <- fread(perm_dist_file)
perm_sum <- fread(perm_summary_file)

stat_col <- pick_perm_stat_col(perm_dt)
obs_info <- pick_observed_stat(perm_sum)

perm_values <- as.numeric(perm_dt[[stat_col]])
perm_values <- perm_values[is.finite(perm_values)]

observed_stat <- as.numeric(obs_info$value)

B <- length(perm_values)
emp_p <- (sum(perm_values >= observed_stat, na.rm = TRUE) + 1) / (B + 1)

plot_dt <- data.table(T_perm = perm_values)
plot_dt[, tail_bin := T_perm >= observed_stat]

null_summary <- data.table(
  scenario = scenario_id,
  replicate = perm_rep_label,
  statistic_column_used = stat_col,
  observed_column_used = obs_info$col,
  B = B,
  observed_statistic = observed_stat,
  empirical_p_right_tail = emp_p
)

fwrite(null_summary, file.path(out_dir, "03_smrf_empirical_null_summary_fixed_format.csv"))

x_range <- range(c(perm_values, observed_stat), finite = TRUE)
x_pad <- diff(x_range) * 0.06
if (!is.finite(x_pad) || x_pad == 0) x_pad <- abs(x_range[1]) * 0.05 + 1e-8

label_text <- paste0(
  "Observed statistic = ", formatC(observed_stat, format = "e", digits = 2),
  "\nEmpirical P = ", formatC(emp_p, format = "f", digits = 4),
  "\nReplicate = ", perm_rep_label
)

p_null <- ggplot(plot_dt, aes(x = T_perm)) +
  geom_histogram(
    data = plot_dt[tail_bin == FALSE],
    bins = 30,
    fill = col_null_light,
    color = "white",
    linewidth = 0.35,
    alpha = 0.95
  ) +
  geom_histogram(
    data = plot_dt[tail_bin == TRUE],
    bins = 30,
    fill = col_null_dark,
    color = "white",
    linewidth = 0.35,
    alpha = 0.95
  ) +
  geom_vline(
    xintercept = observed_stat,
    color = col_obs,
    linetype = "dashed",
    linewidth = 1.1
  ) +
  annotate(
    "label",
    x = Inf,
    y = Inf,
    label = label_text,
    hjust = 1.05,
    vjust = 1.15,
    size = 4.4,
    label.size = 0.35,
    fill = "white",
    color = "black"
  ) +
  coord_cartesian(xlim = c(x_range[1] - x_pad, x_range[2] + x_pad), clip = "off") +
  labs(
    title = paste0("SMRF empirical null distribution - ", scenario_title),
    subtitle = paste0("Representative SMRF replicate ", perm_rep_label, "; null statistic column: ", stat_col),
    x = "Permuted SMRF test statistic",
    y = "Permutation count"
  ) +
  theme_minimal(base_size = 18) +
  theme(
    plot.title = element_text(face = "bold", size = 22, hjust = 0.5, color = "black"),
    plot.subtitle = element_text(size = 15, hjust = 0.5, color = "grey35"),
    axis.title = element_text(face = "bold", size = 17, color = "black"),
    axis.text = element_text(size = 13, color = "black"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_line(color = "grey88", linewidth = 0.45),
    axis.line = element_line(color = "black", linewidth = 0.75),
    plot.margin = margin(10, 25, 10, 10)
  )

ggsave(
  file.path(out_dir, "03_smrf_empirical_null_cassava_combined_ADE.pdf"),
  p_null,
  width = 11.5,
  height = 7.0
)

ggsave(
  file.path(out_dir, "03_smrf_empirical_null_cassava_combined_ADE.png"),
  p_null,
  width = 11.5,
  height = 7.0,
  dpi = plot_dpi
)

## ============================================================
## Plot 4: Detection performance, same 6-bar format as prior plot
## GEMMA significance = Bonferroni across 100 reps
## SMRF localization = FI > 0 across 100 reps
## SMRF significance = only evaluated using rep_001 permutation p-value
## ============================================================

smrf_sig_global <- is.finite(emp_p) && emp_p <= alpha

load_smrf_tp <- function(index, qtn_dt) {
  out <- vector("list", nrow(index))

  for (i in seq_len(nrow(index))) {
    fi <- tryCatch(load_smrf_fi(index$fi_file[i]), error = function(e) NULL)

    if (is.null(fi) || nrow(fi) == 0) {
      out[[i]] <- data.table(
        replicate = index$replicate[i],
        n_tp_exact_loc = 0L,
        n_tp_window_loc = 0L,
        rep_tp_exact_loc = FALSE,
        rep_tp_window_loc = FALSE
      )
      next
    }

    hits <- fi[FI > 0, .(SNP, Chromosome, Position)]

    exact <- detect_exact_qtns(hits, qtn_dt)
    window <- detect_window_qtns(hits, qtn_dt, window_bp)

    out[[i]] <- data.table(
      replicate = index$replicate[i],
      n_tp_exact_loc = sum(exact$detected, na.rm = TRUE),
      n_tp_window_loc = sum(window$detected, na.rm = TRUE),
      rep_tp_exact_loc = any(exact$detected),
      rep_tp_window_loc = any(window$detected)
    )
  }

  rbindlist(out, fill = TRUE)
}

load_lmm_tp <- function(index, qtn_dt) {
  out <- vector("list", nrow(index))

  for (i in seq_len(nrow(index))) {
    dt <- tryCatch(load_gemma_assoc(index$assoc_file[i]), error = function(e) NULL)

    if (is.null(dt) || nrow(dt) == 0) {
      out[[i]] <- data.table(
        replicate = index$replicate[i],
        n_tp_exact_sig = 0L,
        n_tp_window_sig = 0L,
        rep_tp_exact_sig = FALSE,
        rep_tp_window_sig = FALSE
      )
      next
    }

    threshold <- alpha / nrow(dt)

    hits <- dt[P <= threshold, .(SNP, Chromosome, Position)]

    exact <- detect_exact_qtns(hits, qtn_dt)
    window <- detect_window_qtns(hits, qtn_dt, window_bp)

    out[[i]] <- data.table(
      replicate = index$replicate[i],
      n_tp_exact_sig = sum(exact$detected, na.rm = TRUE),
      n_tp_window_sig = sum(window$detected, na.rm = TRUE),
      rep_tp_exact_sig = any(exact$detected),
      rep_tp_window_sig = any(window$detected)
    )
  }

  rbindlist(out, fill = TRUE)
}

smrf_tp <- load_smrf_tp(smrf_index, qtn_dt)
lmm_tp <- load_lmm_tp(gemma_index, qtn_dt)

## SMRF significance is evaluated only for rep_001, because only rep_001 has permutations.
smrf_rep1 <- smrf_tp[replicate == perm_rep]

if (nrow(smrf_rep1) == 0) {
  smrf_rep1 <- data.table(
    replicate = perm_rep,
    n_tp_exact_loc = 0L,
    n_tp_window_loc = 0L,
    rep_tp_exact_loc = FALSE,
    rep_tp_window_loc = FALSE
  )
}

smrf_rep1[, `:=`(
  n_tp_exact_sig = ifelse(smrf_sig_global, n_tp_exact_loc, 0L),
  n_tp_window_sig = ifelse(smrf_sig_global, n_tp_window_loc, 0L),
  rep_tp_exact_sig = smrf_sig_global & rep_tp_exact_loc,
  rep_tp_window_sig = smrf_sig_global & rep_tp_window_loc
)]

fwrite(smrf_tp, file.path(out_dir, "04_smrf_tp_localization_by_replicate.csv"))
fwrite(lmm_tp, file.path(out_dir, "04_lmm_tp_significance_by_replicate.csv"))
fwrite(smrf_rep1, file.path(out_dir, "04_smrf_rep001_significance_for_plot.csv"))

metric_levels <- names(bar_colors)

## Panel A: replicate-level summaries
panelA <- data.table(
  Metric = metric_levels,
  successes = c(
    sum(lmm_tp$rep_tp_window_sig, na.rm = TRUE),
    sum(lmm_tp$rep_tp_exact_sig, na.rm = TRUE),
    sum(smrf_tp$rep_tp_window_loc, na.rm = TRUE),
    sum(smrf_tp$rep_tp_exact_loc, na.rm = TRUE),
    as.integer(smrf_rep1$rep_tp_window_sig[1]),
    as.integer(smrf_rep1$rep_tp_exact_sig[1])
  ),
  total = c(
    nrow(lmm_tp),
    nrow(lmm_tp),
    nrow(smrf_tp),
    nrow(smrf_tp),
    1L,
    1L
  )
)

panelA[, rate_percent := 100 * successes / total]
panelA[, `:=`(lower_percent = NA_real_, upper_percent = NA_real_)]

for (i in seq_len(nrow(panelA))) {
  ci <- get_binom_ci_percent(panelA$successes[i], panelA$total[i])
  panelA$lower_percent[i] <- ci[1]
  panelA$upper_percent[i] <- ci[2]
}

## Panel B: QTN-level summaries
panelB <- data.table(
  Metric = metric_levels,
  successes = c(
    sum(lmm_tp$n_tp_window_sig, na.rm = TRUE),
    sum(lmm_tp$n_tp_exact_sig, na.rm = TRUE),
    sum(smrf_tp$n_tp_window_loc, na.rm = TRUE),
    sum(smrf_tp$n_tp_exact_loc, na.rm = TRUE),
    as.integer(smrf_rep1$n_tp_window_sig[1]),
    as.integer(smrf_rep1$n_tp_exact_sig[1])
  ),
  total = c(
    nrow(lmm_tp) * n_qtn,
    nrow(lmm_tp) * n_qtn,
    nrow(smrf_tp) * n_qtn,
    nrow(smrf_tp) * n_qtn,
    n_qtn,
    n_qtn
  )
)

panelB[, rate_percent := 100 * successes / total]
panelB[, `:=`(lower_percent = NA_real_, upper_percent = NA_real_)]

for (i in seq_len(nrow(panelB))) {
  ci <- get_binom_ci_percent(panelB$successes[i], panelB$total[i])
  panelB$lower_percent[i] <- ci[1]
  panelB$upper_percent[i] <- ci[2]
}

panelA[, Metric := factor(Metric, levels = metric_levels)]
panelB[, Metric := factor(Metric, levels = metric_levels)]

panelA[, label_y := pmin(pmax(upper_percent + 2.0, rate_percent + 4.0), 99.0)]
panelB[, label_y := pmin(pmax(upper_percent + 2.0, rate_percent + 4.0), 99.0)]

fwrite(panelA, file.path(out_dir, "04_detection_panelA_6bar_format.csv"))
fwrite(panelB, file.path(out_dir, "04_detection_panelB_6bar_format.csv"))

build_bar_panel <- function(dt, title_text, y_text) {
  dt <- copy(dt)

  ## Do not draw Clopper-Pearson intervals for zero-height bars.
  ## This avoids misleading tall error bars for SMRF significance metrics
  ## when the permutation-based significance summary is evaluated only in rep_001.
  dt_error <- dt[rate_percent > 0]

  ggplot(dt, aes(x = Metric, y = rate_percent, fill = Metric)) +
    geom_col(width = 0.70, color = "black", linewidth = 0.35) +
    geom_errorbar(
      data = dt_error,
      aes(ymin = lower_percent, ymax = upper_percent),
      width = 0.18,
      linewidth = 0.45,
      color = "black"
    ) +
    geom_text(
      aes(y = label_y, label = sprintf("%.1f", rate_percent)),
      fontface = "bold",
      size = 3.2,
      color = "black"
    ) +
    scale_fill_manual(values = bar_colors, guide = "none") +
    scale_y_continuous(
      limits = c(0, 103),
      breaks = seq(0, 100, by = 20),
      expand = expansion(mult = c(0, 0))
    ) +
    labs(
      title = title_text,
      x = NULL,
      y = y_text
    ) +
    theme_minimal(base_size = 13) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = 13.5, color = "black"),
      axis.title.y = element_text(face = "bold", size = 12.5, color = "black"),
      axis.text.x = element_text(face = "bold", size = 8.5, color = "black"),
      axis.text.y = element_text(size = 10.5, color = "black"),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      panel.grid.major.y = element_line(color = "grey85", linewidth = 0.35),
      axis.line = element_line(color = "black", linewidth = 0.55),
      plot.margin = margin(6, 8, 6, 8)
    )
}

pA <- build_bar_panel(
  panelA,
  "Replicates with at least one true positive",
  "Replicates with ≥1 TP (%)"
)

pB <- build_bar_panel(
  panelB,
  "Mean QTN-level detection rate",
  "Mean QTN-level detection rate (%)"
)

p_tp <- (
  pA + pB + plot_layout(widths = c(1, 1))
) +
  plot_annotation(
    title = "Detection performance across replicate- and QTN-level summaries",
    subtitle = "Cassava combined ADE scenario; window-based detection used ±1 Mb around each simulated QTN",
    tag_levels = "A",
    theme = theme(
      plot.title = element_text(face = "bold", size = 15.5, hjust = 0.5, color = "black"),
      plot.subtitle = element_text(size = 11.5, hjust = 0.5, color = "grey25"),
      plot.tag = element_text(face = "bold", size = 14, color = "black")
    )
  )

ggsave(
  file.path(out_dir, "04_true_positive_detection_cassava_combined_ADE.pdf"),
  p_tp,
  width = 12.0,
  height = 6.1
)

ggsave(
  file.path(out_dir, "04_true_positive_detection_cassava_combined_ADE.png"),
  p_tp,
  width = 12.0,
  height = 6.1,
  dpi = plot_dpi
)

status <- data.table(
  scenario = scenario_id,
  smrf_dir = smrf_dir,
  gemma_dir = gemma_dir,
  qtn_dir = qtn_dir,
  output_dir = out_dir,
  smrf_reps = nrow(smrf_index),
  gemma_reps = nrow(gemma_index),
  common_reps = length(common_reps),
  permutation_replicate_used_for_smrf_significance = perm_rep_label,
  n_unique_qtn_positions = n_qtn,
  empirical_p_rep001 = emp_p,
  smrf_significant_rep001 = smrf_sig_global
)

fwrite(status, file.path(out_dir, "cassava_combined_ADE_fixed_null_TP_status.csv"))

cat("\n===== DONE: fixed null + TP plots =====\n")
print(status)

cat("\nOutput directory:\n")
cat(out_dir, "\n")
