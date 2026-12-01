## ============================================================
## Ames / maize weak additive global LD-window plots
## Supplementary-style 3-panel figure:
## A. Genome-WiFi across LD thresholds
## B. Replicate-level detection rate
## C. GEMMA Manhattan across LD thresholds
## ============================================================

.libPaths(c("~/smrf_project/Rlibs", .libPaths()))

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(grid)
})

## -----------------------------
## Settings
## -----------------------------

project_root <- "/u/talissa2/smrf_project"

scenario_name <- "weak_additive"

alpha <- 0.05
window_bp <- 1000000L
plot_dpi <- 600

ld_levels <- data.table(
  ld_label = c("0p1", "0p3", "0p5", "0p7"),
  ld_text  = c(expression(r^2 >= 0.1), expression(r^2 >= 0.3),
               expression(r^2 >= 0.5), expression(r^2 >= 0.7)),
  ld_name  = c("r2_ge_0.1", "r2_ge_0.3", "r2_ge_0.5", "r2_ge_0.7"),
  ld_pretty = c("r² >= 0.1", "r² >= 0.3", "r² >= 0.5", "r² >= 0.7")
)

ld_colors <- c(
  "r² >= 0.1" = "#55B6E8",
  "r² >= 0.3" = "#F28E2B",
  "r² >= 0.5" = "#7B4AB2",
  "r² >= 0.7" = "#D6009F"
)

bar_colors <- c(
  "LMM ±1 Mb Sig." = "#E04B52",
  "LMM Exact Sig." = "#F5A033",
  "SMRF ±1 Mb Loc." = "#8E5BB7",
  "SMRF Exact Loc." = "#59A9C9"
)

qtn_color <- "#FF6A00"
bonf_color <- "#4A4A4A"

out_dir <- file.path(project_root, "results/ames_weak_additive_ld_supplementary_style")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

## Ames weak additive QTNs
qtn_dt <- data.table(
  qtn_label = c("QTN 1", "QTN 2"),
  Chromosome = c("5", "3"),
  Position = c(64116446, 46131131),
  SNP = c("S5_64116446", "S3_46131131")
)

fwrite(qtn_dt, file.path(out_dir, "ames_weak_additive_qtn_table_used.csv"))

## -----------------------------
## Helpers
## -----------------------------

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

  idx <- grepl("^S[0-9]+_[0-9]+$", marker_vector, ignore.case = TRUE)

  if (any(idx)) {
    chr[idx] <- sub("^S([0-9]+)_[0-9]+$", "\\1", marker_vector[idx], ignore.case = TRUE)
    pos[idx] <- as.numeric(sub("^S[0-9]+_([0-9]+)$", "\\1", marker_vector[idx], ignore.case = TRUE))
  }

  data.table(SNP = marker_vector, Chromosome = chr, Position = pos)
}

build_chr_metadata <- function(dt) {
  chr_meta <- dt[
    !is.na(Chromosome) & is.finite(Position),
    .(chr_len = max(Position, na.rm = TRUE)),
    by = Chromosome
  ]

  chr_meta[, chr_num := suppressWarnings(as.integer(Chromosome))]
  chr_meta <- chr_meta[chr_num %in% 1:10]
  setorder(chr_meta, chr_num)
  chr_meta[, offset := shift(cumsum(chr_len), fill = 0)]
  chr_meta[, mid := offset + chr_len / 2]

  chr_meta
}

add_cumulative_position <- function(dt, chr_meta) {
  out <- merge(
    copy(dt),
    chr_meta[, .(Chromosome, offset)],
    by = "Chromosome",
    all.x = TRUE,
    sort = FALSE
  )
  out[, pos_cum := Position + offset]
  out
}

get_binom_ci <- function(successes, total) {
  if (!is.finite(total) || total <= 0) return(c(NA_real_, NA_real_))
  binom.test(successes, total)$conf.int
}

detect_exact <- function(hits, qtn_dt) {
  if (is.null(hits) || nrow(hits) == 0) return(rep(FALSE, nrow(qtn_dt)))

  vapply(seq_len(nrow(qtn_dt)), function(i) {
    any(
      as.character(hits$Chromosome) == as.character(qtn_dt$Chromosome[i]) &
        as.numeric(hits$Position) == as.numeric(qtn_dt$Position[i]),
      na.rm = TRUE
    )
  }, logical(1))
}

detect_window <- function(hits, qtn_dt, window_bp = 1000000L) {
  if (is.null(hits) || nrow(hits) == 0) return(rep(FALSE, nrow(qtn_dt)))

  vapply(seq_len(nrow(qtn_dt)), function(i) {
    any(
      as.character(hits$Chromosome) == as.character(qtn_dt$Chromosome[i]) &
        abs(as.numeric(hits$Position) - as.numeric(qtn_dt$Position[i])) <= window_bp,
      na.rm = TRUE
    )
  }, logical(1))
}

## -----------------------------
## File discovery
## -----------------------------

find_smrf_files <- function(ld_label) {
  d <- file.path(project_root, "results", paste0("scenario_weak_additive_global_ld_r2_", ld_label))

  files <- list.files(
    d,
    pattern = "^feature_importance.*\\.csv$",
    recursive = TRUE,
    full.names = TRUE
  )

  idx <- data.table(ld_label = ld_label, fi_file = files)
  idx[, replicate := vapply(fi_file, extract_rep_id, integer(1))]
  idx <- idx[!is.na(replicate)]
  setorder(idx, replicate)
  unique(idx, by = c("ld_label", "replicate"))
}

find_gemma_files <- function(ld_label) {
  candidates <- c(
    file.path(project_root, "gemma_runs", paste0("scenario_weak_additive_global_ld_r2_", ld_label)),
    file.path(project_root, "gemma_runs", paste0("scenario_weak_additive_ld_r2_", ld_label))
  )

  files <- character()

  for (d in candidates) {
    if (dir.exists(d)) {
      files <- c(
        files,
        list.files(
          d,
          pattern = "\\.assoc\\.txt$",
          recursive = TRUE,
          full.names = TRUE
        )
      )
    }
  }

  idx <- data.table(ld_label = ld_label, assoc_file = files)
  idx[, replicate := vapply(assoc_file, extract_rep_id, integer(1))]
  idx <- idx[!is.na(replicate)]
  setorder(idx, replicate)
  unique(idx, by = c("ld_label", "replicate"))
}

smrf_index <- rbindlist(lapply(ld_levels$ld_label, find_smrf_files), fill = TRUE)
gemma_index <- rbindlist(lapply(ld_levels$ld_label, find_gemma_files), fill = TRUE)

status_counts <- merge(
  smrf_index[, .(smrf_reps = .N), by = ld_label],
  gemma_index[, .(gemma_reps = .N), by = ld_label],
  by = "ld_label",
  all = TRUE
)

status_counts <- merge(status_counts, ld_levels[, .(ld_label, ld_pretty)], by = "ld_label", all.x = TRUE)
setorder(status_counts, ld_label)

fwrite(status_counts, file.path(out_dir, "ames_weak_additive_ld_file_counts.csv"))

cat("\n===== File counts =====\n")
print(status_counts)

if (any(is.na(status_counts$smrf_reps)) || any(status_counts$smrf_reps < 100)) {
  warning("Some SMRF LD thresholds have fewer than 100 reps.")
}

if (any(is.na(status_counts$gemma_reps)) || any(status_counts$gemma_reps < 100)) {
  warning("Some GEMMA LD thresholds have fewer than 100 reps.")
}

## -----------------------------
## Loaders
## -----------------------------

load_smrf_fi <- function(fi_file) {
  raw <- fread(fi_file)

  snp_col <- choose_col(names(raw), c("SNP", "marker", "rs", "rs#", "snp_id"))
  fi_col <- choose_col(names(raw), c("feature_importance", "Importance", "importance", "FI"))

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
  dt <- dt[as.integer(Chromosome) %in% 1:10]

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
  dt <- dt[as.integer(Chromosome) %in% 1:10]
  dt <- dt[!is.na(Chromosome) & is.finite(Position) & is.finite(P) & P > 0 & P <= 1]

  dt
}

## -----------------------------
## Select representative replicate
## -----------------------------

rep_scores <- rbindlist(lapply(seq_len(nrow(smrf_index)), function(i) {
  fi <- tryCatch(load_smrf_fi(smrf_index$fi_file[i]), error = function(e) NULL)

  if (is.null(fi) || nrow(fi) == 0) {
    return(data.table(
      ld_label = smrf_index$ld_label[i],
      replicate = smrf_index$replicate[i],
      max_FI = NA_real_,
      sum_FI = NA_real_,
      n_nonzero = NA_integer_
    ))
  }

  data.table(
    ld_label = smrf_index$ld_label[i],
    replicate = smrf_index$replicate[i],
    max_FI = max(fi$FI, na.rm = TRUE),
    sum_FI = sum(fi$FI, na.rm = TRUE),
    n_nonzero = sum(fi$FI > 0, na.rm = TRUE)
  )
}), fill = TRUE)

rep_summary <- rep_scores[
  ,
  .(
    mean_max_FI = mean(max_FI, na.rm = TRUE),
    mean_sum_FI = mean(sum_FI, na.rm = TRUE),
    mean_n_nonzero = mean(n_nonzero, na.rm = TRUE),
    n_thresholds = .N
  ),
  by = replicate
]

setorder(rep_summary, -mean_max_FI, -mean_sum_FI, -mean_n_nonzero, replicate)

representative_rep <- rep_summary$replicate[1]

cat("\nRepresentative replicate selected:", representative_rep, "\n")

fwrite(rep_scores, file.path(out_dir, "representative_replicate_scores_by_threshold.csv"))
fwrite(rep_summary, file.path(out_dir, "representative_replicate_summary.csv"))

## -----------------------------
## Build Panel A data
## -----------------------------

panelA_list <- list()

for (lab in ld_levels$ld_label) {
  fi_file <- smrf_index[ld_label == lab & replicate == representative_rep, fi_file][1]

  if (is.na(fi_file)) next

  fi <- load_smrf_fi(fi_file)

  fi[, ld_label := lab]
  fi <- merge(fi, ld_levels[, .(ld_label, ld_pretty)], by = "ld_label", all.x = TRUE)

  panelA_list[[lab]] <- fi
}

panelA_dt <- rbindlist(panelA_list, fill = TRUE)

## Use full GEMMA chromosome metadata from the broadest LD threshold if available
gemma_base_file <- gemma_index[ld_label == "0p1" & replicate == representative_rep, assoc_file][1]
if (is.na(gemma_base_file)) {
  gemma_base_file <- gemma_index[replicate == representative_rep, assoc_file][1]
}

base_assoc <- load_gemma_assoc(gemma_base_file)
chr_meta <- build_chr_metadata(base_assoc)

panelA_dt <- add_cumulative_position(panelA_dt, chr_meta)
panelA_dt <- panelA_dt[!is.na(pos_cum)]

qtn_plot <- add_cumulative_position(qtn_dt, chr_meta)
qtn_plot <- qtn_plot[!is.na(pos_cum)]

fwrite(panelA_dt, file.path(out_dir, "panelA_genome_wifi_data.csv"))

## -----------------------------
## Build Panel C data
## -----------------------------

panelC_list <- list()

for (lab in ld_levels$ld_label) {
  assoc_file <- gemma_index[ld_label == lab & replicate == representative_rep, assoc_file][1]

  if (is.na(assoc_file)) next

  assoc <- load_gemma_assoc(assoc_file)
  assoc[, ld_label := lab]
  assoc <- merge(assoc, ld_levels[, .(ld_label, ld_pretty)], by = "ld_label", all.x = TRUE)
  assoc[, logP := -log10(P)]

  panelC_list[[lab]] <- assoc
}

panelC_dt <- rbindlist(panelC_list, fill = TRUE)
panelC_dt <- add_cumulative_position(panelC_dt, chr_meta)
panelC_dt <- panelC_dt[!is.na(pos_cum)]

bonf_p <- alpha / max(panelC_dt[ld_label == "0p1", .N], 1)
bonf_y <- -log10(bonf_p)

fwrite(panelC_dt, file.path(out_dir, "panelC_manhattan_data.csv"))

## -----------------------------
## Build Panel B detection data
## -----------------------------

get_smrf_detection_one <- function(fi_file) {
  fi <- load_smrf_fi(fi_file)
  hits <- fi[FI > 0, .(SNP, Chromosome, Position)]

  exact <- detect_exact(hits, qtn_dt)
  window <- detect_window(hits, qtn_dt, window_bp)

  list(
    rep_exact = any(exact),
    rep_window = any(window)
  )
}

get_lmm_detection_one <- function(assoc_file) {
  assoc <- load_gemma_assoc(assoc_file)
  threshold <- alpha / nrow(assoc)

  hits <- assoc[P <= threshold, .(SNP, Chromosome, Position)]

  exact <- detect_exact(hits, qtn_dt)
  window <- detect_window(hits, qtn_dt, window_bp)

  list(
    rep_exact = any(exact),
    rep_window = any(window)
  )
}

tp_by_rep <- list()

for (lab in ld_levels$ld_label) {
  smrf_lab <- smrf_index[ld_label == lab]
  gemma_lab <- gemma_index[ld_label == lab]

  reps <- intersect(smrf_lab$replicate, gemma_lab$replicate)

  for (r in reps) {
    smrf_file <- smrf_lab[replicate == r, fi_file][1]
    gemma_file <- gemma_lab[replicate == r, assoc_file][1]

    sdet <- tryCatch(get_smrf_detection_one(smrf_file), error = function(e) {
      list(rep_exact = FALSE, rep_window = FALSE)
    })

    ldet <- tryCatch(get_lmm_detection_one(gemma_file), error = function(e) {
      list(rep_exact = FALSE, rep_window = FALSE)
    })

    tp_by_rep[[paste(lab, r, sep = "_")]] <- data.table(
      ld_label = lab,
      replicate = r,
      lmm_window_sig = ldet$rep_window,
      lmm_exact_sig = ldet$rep_exact,
      smrf_window_loc = sdet$rep_window,
      smrf_exact_loc = sdet$rep_exact
    )
  }
}

tp_by_rep <- rbindlist(tp_by_rep, fill = TRUE)

fwrite(tp_by_rep, file.path(out_dir, "panelB_detection_by_replicate.csv"))

panelB_dt <- rbindlist(lapply(ld_levels$ld_label, function(lab) {
  dd <- tp_by_rep[ld_label == lab]

  metrics <- data.table(
    Metric = c("LMM ±1 Mb Sig.", "LMM Exact Sig.", "SMRF ±1 Mb Loc.", "SMRF Exact Loc."),
    successes = c(
      sum(dd$lmm_window_sig, na.rm = TRUE),
      sum(dd$lmm_exact_sig, na.rm = TRUE),
      sum(dd$smrf_window_loc, na.rm = TRUE),
      sum(dd$smrf_exact_loc, na.rm = TRUE)
    ),
    total = nrow(dd)
  )

  metrics[, detection_rate := successes / total]
  metrics[, `:=`(lower = NA_real_, upper = NA_real_)]

  for (i in seq_len(nrow(metrics))) {
    ci <- get_binom_ci(metrics$successes[i], metrics$total[i])
    metrics$lower[i] <- ci[1]
    metrics$upper[i] <- ci[2]
  }

  metrics[, ld_label := lab]
  metrics
}), fill = TRUE)

panelB_dt <- merge(panelB_dt, ld_levels[, .(ld_label, ld_pretty)], by = "ld_label", all.x = TRUE)
panelB_dt[, ld_pretty := factor(ld_pretty, levels = ld_levels$ld_pretty)]
panelB_dt[, Metric := factor(Metric, levels = names(bar_colors))]
panelB_dt[, label_y := pmin(pmax(upper + 0.025, detection_rate + 0.035), 0.985)]

fwrite(panelB_dt, file.path(out_dir, "panelB_detection_summary.csv"))

## -----------------------------
## Plotting
## -----------------------------

chr_breaks <- chr_meta$mid
chr_labels <- chr_meta$Chromosome

## QTN lines and labels
qtn_plot[, label_y_wifi := c(0.98, 0.98)]
qtn_plot[, label_y_manhattan := 14.4]

panelA_dt[, FI_plot := pmin(FI, 1)]

pA <- ggplot() +
  geom_vline(
    data = chr_meta,
    aes(xintercept = offset),
    color = "grey80",
    linetype = "dashed",
    linewidth = 0.35
  ) +
  geom_vline(
    data = qtn_plot,
    aes(xintercept = pos_cum),
    color = qtn_color,
    linetype = "dashed",
    linewidth = 0.75
  ) +
  geom_point(
    data = panelA_dt,
    aes(x = pos_cum, y = FI_plot, color = ld_pretty),
    size = 0.65,
    alpha = 0.80
  ) +
  geom_text(
    data = qtn_plot,
    aes(x = pos_cum, y = label_y_wifi, label = qtn_label),
    color = qtn_color,
    fontface = "bold",
    size = 3.0,
    vjust = -0.15
  ) +
  scale_color_manual(
    values = ld_colors,
    name = "LD threshold",
    labels = ld_levels$ld_text,
    drop = FALSE
  ) +
  scale_x_continuous(
    breaks = chr_breaks,
    labels = chr_labels,
    expand = expansion(mult = c(0.005, 0.005))
  ) +
  scale_y_continuous(
    limits = c(0, 1.02),
    breaks = seq(0, 1, by = 0.2),
    expand = expansion(mult = c(0, 0.01))
  ) +
  labs(
    x = "Chromosome",
    y = "Feature importance"
  ) +
  theme_classic(base_size = 13) +
  theme(
    axis.title = element_text(face = "bold", color = "black"),
    axis.text = element_text(color = "black"),
    axis.line = element_line(color = "black", linewidth = 0.65),
    legend.position = c(0.965, 0.56),
    legend.justification = c(1, 0.5),
    legend.background = element_rect(fill = "white", color = "black", linewidth = 0.35),
    legend.title = element_text(face = "bold", size = 9),
    legend.text = element_text(size = 8),
    plot.margin = margin(4, 6, 4, 6)
  )

pB <- ggplot(panelB_dt, aes(x = ld_pretty, y = detection_rate, fill = Metric)) +
  geom_col(
    position = position_dodge(width = 0.82),
    width = 0.72,
    color = "black",
    linewidth = 0.35
  ) +
  geom_errorbar(
    aes(ymin = lower, ymax = upper),
    position = position_dodge(width = 0.82),
    width = 0.16,
    linewidth = 0.45,
    color = "black"
  ) +
  geom_text(
    aes(y = label_y, label = sprintf("%.2f", detection_rate)),
    position = position_dodge(width = 0.82),
    fontface = "bold",
    size = 2.5,
    color = "black"
  ) +
  scale_fill_manual(values = bar_colors, name = NULL, drop = FALSE) +
  scale_y_continuous(
    limits = c(0, 1.04),
    breaks = seq(0, 1, by = 0.2),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(
    x = "LD threshold",
    y = "Replicate-level detection rate"
  ) +
  theme_classic(base_size = 13) +
  theme(
    axis.title = element_text(face = "bold", color = "black"),
    axis.text = element_text(color = "black"),
    axis.text.x = element_text(face = "bold"),
    axis.line = element_line(color = "black", linewidth = 0.65),
    panel.grid.major.y = element_line(color = "grey88", linewidth = 0.35),
    legend.position = c(0.965, 0.55),
    legend.justification = c(1, 0.5),
    legend.background = element_rect(fill = "white", color = "black", linewidth = 0.35),
    legend.text = element_text(size = 8),
    plot.margin = margin(4, 6, 4, 6)
  )

panelC_dt[, logP_plot := pmin(logP, 15)]

pC <- ggplot() +
  geom_vline(
    data = chr_meta,
    aes(xintercept = offset),
    color = "grey80",
    linetype = "dashed",
    linewidth = 0.35
  ) +
  geom_vline(
    data = qtn_plot,
    aes(xintercept = pos_cum),
    color = qtn_color,
    linetype = "dashed",
    linewidth = 0.75
  ) +
  geom_point(
    data = panelC_dt,
    aes(x = pos_cum, y = logP_plot, color = ld_pretty),
    size = 0.65,
    alpha = 0.80
  ) +
  geom_hline(
    yintercept = min(bonf_y, 15),
    color = bonf_color,
    linetype = "dotted",
    linewidth = 0.85
  ) +
  annotate(
    "text",
    x = max(panelC_dt$pos_cum, na.rm = TRUE) * 0.965,
    y = min(bonf_y, 15) + 0.18,
    label = "Bonferroni",
    color = bonf_color,
    size = 3.0,
    hjust = 1
  ) +
  geom_text(
    data = qtn_plot,
    aes(x = pos_cum, y = label_y_manhattan, label = qtn_label),
    color = qtn_color,
    fontface = "bold",
    size = 3.0,
    vjust = -0.1
  ) +
  scale_color_manual(
    values = ld_colors,
    name = "LD threshold",
    labels = ld_levels$ld_text,
    drop = FALSE
  ) +
  scale_x_continuous(
    breaks = chr_breaks,
    labels = chr_labels,
    expand = expansion(mult = c(0.005, 0.005))
  ) +
  scale_y_continuous(
    limits = c(0, 15.2),
    breaks = seq(0, 15, by = 2.5),
    expand = expansion(mult = c(0, 0.01))
  ) +
  labs(
    x = "Chromosome",
    y = expression(-log[10](italic(P)))
  ) +
  theme_classic(base_size = 13) +
  theme(
    axis.title = element_text(face = "bold", color = "black"),
    axis.text = element_text(color = "black"),
    axis.line = element_line(color = "black", linewidth = 0.65),
    legend.position = c(0.965, 0.62),
    legend.justification = c(1, 0.5),
    legend.background = element_rect(fill = "white", color = "black", linewidth = 0.35),
    legend.title = element_text(face = "bold", size = 9),
    legend.text = element_text(size = 8),
    plot.margin = margin(4, 6, 4, 6)
  )

combined_plot <- (
  pA / pB / pC +
    plot_layout(heights = c(1.05, 1.0, 1.05))
) +
  plot_annotation(
    title = "Weak additive scenario",
    subtitle = "Ames panel; global LD-window subsets around simulated QTNs",
    tag_levels = "A",
    theme = theme(
      plot.title = element_text(face = "bold", size = 20, hjust = 0.5, color = "black"),
      plot.subtitle = element_text(size = 13, hjust = 0.5, color = "black", face = "italic"),
      plot.tag = element_text(face = "bold", size = 16, color = "black")
    )
  )

ggsave(
  file.path(out_dir, "ames_weak_additive_LD_supplementary_style_ABC.pdf"),
  combined_plot,
  width = 12.8,
  height = 9.4
)

ggsave(
  file.path(out_dir, "ames_weak_additive_LD_supplementary_style_ABC.png"),
  combined_plot,
  width = 12.8,
  height = 9.4,
  dpi = plot_dpi
)

status <- data.table(
  scenario = scenario_name,
  output_dir = out_dir,
  representative_rep = representative_rep,
  n_qtn = nrow(qtn_dt),
  bonferroni_threshold = bonf_p,
  bonferroni_y = bonf_y
)

status <- cbind(status, dcast(status_counts, . ~ ld_label, value.var = "smrf_reps")[, . := NULL])
fwrite(status, file.path(out_dir, "ames_weak_additive_LD_plot_status.csv"))

cat("\n===== DONE: Ames weak additive LD supplementary-style plot =====\n")
cat("Representative replicate:", representative_rep, "\n")
cat("Output directory:", out_dir, "\n")
cat("\nPDF:\n")
cat(file.path(out_dir, "ames_weak_additive_LD_supplementary_style_ABC.pdf"), "\n")
cat("\nPNG:\n")
cat(file.path(out_dir, "ames_weak_additive_LD_supplementary_style_ABC.png"), "\n")
