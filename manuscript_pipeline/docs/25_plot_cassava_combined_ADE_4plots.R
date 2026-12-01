## ============================================================
## Cassava combined ADE plots -- corrected version
## 1. SMRF Genome-WiFi
## 2. LMM/GEMMA Manhattan
## 3. SMRF empirical null distribution, right-tail test
## 4. True-positive detection by architecture: Additive, Dominance, Epistatic
## ============================================================

.libPaths(c("~/smrf_project/Rlibs", .libPaths()))

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(grid)
})

alpha <- 0.05
window_bp <- 1000000L

project_root <- "/u/talissa2/smrf_project"

scenario_id <- "cassava_combined_ADE"

smrf_dir <- "/scratch/talissa2/smrf_project_offload/cassava_project/results/cassava_combined_ADE"
gemma_dir <- "/scratch/talissa2/smrf_project_offload/gemma_runs/cassava/output/cassava_combined_ADE"
qtn_dir <- file.path(project_root, "cassava_project/simulation/cassava_combined_ADE")

out_dir <- file.path(
  project_root,
  "cassava_project/results/cassava_combined_ADE_4plots"
)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

wifi_y_max <- 1.0
manhattan_y_max <- 15
plot_dpi <- 600

chr_color_1 <- "#2F6BFF"
chr_color_2 <- "#F28E6B"
qtn_line_color <- "#22B8CF"
qtn_label_color <- "#0077B6"
significant_color <- "#D81B60"
bonferroni_color <- "#4A4A4A"

method_colors <- c(
  "LMM" = "#E76F51",
  "SMRF" = "#0077B6"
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
    if (!identical(out, x)) {
      return(suppressWarnings(as.integer(out)))
    }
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

build_chr_metadata <- function(dt) {
  chr_meta <- dt[
    !is.na(Chromosome) & is.finite(Position),
    .(chr_len = max(Position, na.rm = TRUE)),
    by = Chromosome
  ]

  chr_meta[, chr_num := suppressWarnings(as.integer(Chromosome))]
  setorder(chr_meta, chr_num)
  chr_meta[, chr_num := NULL]
  chr_meta[, offset := shift(cumsum(chr_len), fill = 0)]
  chr_meta[, mid := offset + chr_len / 2]

  chr_meta
}

prepare_qtn_positions <- function(qtn_dt, chr_metadata) {
  q <- copy(qtn_dt)

  q <- merge(
    q,
    chr_metadata[, .(Chromosome, offset)],
    by = "Chromosome",
    all.x = TRUE,
    sort = FALSE
  )

  q[, pos_cum := Position + offset]
  q
}

assign_qtn_label_levels <- function(qtn_plot_dt, genome_width, max_levels = 4L, proximity_fraction = 0.035) {
  q <- copy(qtn_plot_dt)
  if (nrow(q) == 0) return(q)

  setorder(q, pos_cum)
  proximity_distance <- genome_width * proximity_fraction
  q[, label_level := 1L]

  last_position_by_level <- rep(-Inf, max_levels)

  for (i in seq_len(nrow(q))) {
    current_x <- q$pos_cum[i]
    available_level <- NA_integer_

    for (level_i in seq_len(max_levels)) {
      if (current_x - last_position_by_level[level_i] >= proximity_distance) {
        available_level <- level_i
        break
      }
    }

    if (is.na(available_level)) available_level <- which.min(last_position_by_level)

    q$label_level[i] <- available_level
    last_position_by_level[available_level] <- current_x
  }

  q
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

get_binom_ci <- function(successes, total) {
  if (!is.finite(total) || total <= 0) return(c(NA_real_, NA_real_))
  binom.test(successes, total)$conf.int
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

qtn_dt <- unique(qtn_dt, by = c("architecture", "Chromosome", "Position"))
qtn_dt[, qtn_label := paste0(substr(architecture, 1, 1), seq_len(.N)), by = architecture]

fwrite(qtn_dt, file.path(out_dir, "cassava_combined_ADE_qtn_table_used.csv"))

cat("Number of unique QTN SNP positions:", nrow(qtn_dt), "\n")
print(qtn_dt)

## ============================================================
## File discovery
## ============================================================

smrf_index <- data.table(
  fi_file = list.files(
    smrf_dir,
    pattern = "^feature_importance.*\\.csv$",
    recursive = TRUE,
    full.names = TRUE
  )
)

if (nrow(smrf_index) == 0) stop("No SMRF feature_importance.csv files found.")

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

if (nrow(gemma_index) == 0) stop("No GEMMA assoc files found.")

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

fwrite(smrf_index, file.path(out_dir, "smrf_file_index.csv"))
fwrite(gemma_index, file.path(out_dir, "gemma_file_index.csv"))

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
## Representative replicate
## ============================================================

ranking <- rbindlist(lapply(seq_len(nrow(smrf_index)), function(i) {
  fi <- load_smrf_fi(smrf_index$fi_file[i])
  data.table(
    replicate = smrf_index$replicate[i],
    global_max_FI = max(fi$FI, na.rm = TRUE),
    global_sum_FI = sum(fi$FI, na.rm = TRUE),
    n_nonzero = sum(fi$FI > 0, na.rm = TRUE)
  )
}), fill = TRUE)

setorder(ranking, -global_max_FI, -global_sum_FI, -n_nonzero, replicate)
selected_rep <- ranking$replicate[1]

cat("Representative replicate:", selected_rep, "\n")

fwrite(ranking, file.path(out_dir, "representative_replicate_ranking.csv"))

fi_dt <- load_smrf_fi(smrf_index[replicate == selected_rep, fi_file][1])
assoc_dt <- load_gemma_assoc(gemma_index[replicate == selected_rep, assoc_file][1])

## ============================================================
## Plot 1: Genome-WiFi
## ============================================================

baseline <- unique(assoc_dt[, .(SNP, Chromosome, Position)])

fi_map <- fi_dt[
  ,
  .(FI = max(FI, na.rm = TRUE)),
  by = .(Chromosome, Position)
]

wifi_dt <- merge(
  baseline,
  fi_map,
  by = c("Chromosome", "Position"),
  all.x = TRUE,
  sort = FALSE
)

wifi_dt[is.na(FI), FI := 0]

chr_meta <- build_chr_metadata(wifi_dt)

wifi_dt <- merge(
  wifi_dt,
  chr_meta[, .(Chromosome, offset)],
  by = "Chromosome",
  all.x = TRUE,
  sort = FALSE
)

wifi_dt[, pos_cum := Position + offset]

q <- prepare_qtn_positions(qtn_dt, chr_meta)
q <- q[!is.na(pos_cum)]

genome_width <- max(chr_meta$offset + chr_meta$chr_len, na.rm = TRUE)
q <- assign_qtn_label_levels(q, genome_width)

heights <- c(0.965, 0.89, 0.815, 0.74) * wifi_y_max
q[, label_y := heights[pmin(label_level, length(heights))]]

chr_levels <- chr_meta$Chromosome
chr_colors <- setNames(rep(c(chr_color_1, chr_color_2), length.out = length(chr_levels)), chr_levels)

wifi_dt[, Chromosome_factor := factor(Chromosome, levels = chr_levels)]

p_wifi <- ggplot() +
  geom_vline(
    data = q,
    aes(xintercept = pos_cum),
    color = qtn_line_color,
    linetype = "dashed",
    linewidth = 0.45,
    alpha = 0.85
  ) +
  geom_point(
    data = wifi_dt,
    aes(x = pos_cum, y = pmin(FI, wifi_y_max), color = Chromosome_factor),
    size = 0.55,
    alpha = 0.70
  ) +
  geom_label(
    data = q,
    aes(x = pos_cum, y = label_y, label = qtn_label),
    color = qtn_label_color,
    fill = "white",
    fontface = "bold",
    size = 2.15,
    linewidth = 0,
    label.padding = unit(0.05, "lines")
  ) +
  scale_color_manual(values = chr_colors, guide = "none") +
  scale_x_continuous(
    breaks = chr_meta$mid,
    labels = chr_meta$Chromosome,
    expand = expansion(mult = c(0.005, 0.005))
  ) +
  scale_y_continuous(
    limits = c(0, wifi_y_max),
    breaks = seq(0, 1, by = 0.2),
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    title = "SMRF Genome-WiFi",
    subtitle = "Cassava combined ADE scenario",
    x = "Chromosome",
    y = "Feature importance"
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.line = element_line(color = "black", linewidth = 0.55),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(color = "black"),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 15),
    plot.subtitle = element_text(hjust = 0.5, color = "grey30")
  )

ggsave(file.path(out_dir, "01_genome_wifi_cassava_combined_ADE.pdf"), p_wifi, width = 12, height = 5.5)
ggsave(file.path(out_dir, "01_genome_wifi_cassava_combined_ADE.png"), p_wifi, width = 12, height = 5.5, dpi = plot_dpi)

fwrite(wifi_dt, file.path(out_dir, "01_genome_wifi_data.csv"))

## ============================================================
## Plot 2: Manhattan
## ============================================================

chr_meta_m <- build_chr_metadata(assoc_dt)

man_dt <- merge(
  assoc_dt,
  chr_meta_m[, .(Chromosome, offset)],
  by = "Chromosome",
  all.x = TRUE,
  sort = FALSE
)

man_dt[, pos_cum := Position + offset]
man_dt[, logP := -log10(P)]
man_dt[, logP_plot := pmin(logP, manhattan_y_max)]

bonf_p <- alpha / nrow(man_dt)
bonf_y <- -log10(bonf_p)

man_dt[, significant := P <= bonf_p]

q_m <- prepare_qtn_positions(qtn_dt, chr_meta_m)
q_m <- q_m[!is.na(pos_cum)]

genome_width_m <- max(chr_meta_m$offset + chr_meta_m$chr_len, na.rm = TRUE)
q_m <- assign_qtn_label_levels(q_m, genome_width_m)

label_heights <- c(14.4, 13.7, 13.0, 12.3)
q_m[, label_y := label_heights[pmin(label_level, length(label_heights))]]

chr_levels_m <- chr_meta_m$Chromosome
chr_colors_m <- setNames(rep(c(chr_color_1, chr_color_2), length.out = length(chr_levels_m)), chr_levels_m)

man_dt[, Chromosome_factor := factor(Chromosome, levels = chr_levels_m)]

p_manhattan <- ggplot() +
  geom_vline(
    data = q_m,
    aes(xintercept = pos_cum),
    color = qtn_line_color,
    linetype = "dashed",
    linewidth = 0.45,
    alpha = 0.85
  ) +
  geom_point(
    data = man_dt[significant == FALSE],
    aes(x = pos_cum, y = logP_plot, color = Chromosome_factor),
    size = 0.65,
    alpha = 0.70
  ) +
  geom_point(
    data = man_dt[significant == TRUE],
    aes(x = pos_cum, y = logP_plot),
    color = significant_color,
    size = 1.1,
    alpha = 0.95
  ) +
  geom_hline(
    yintercept = min(bonf_y, manhattan_y_max),
    color = bonferroni_color,
    linetype = "dotted",
    linewidth = 0.65
  ) +
  annotate(
    "text",
    x = Inf,
    y = min(bonf_y, manhattan_y_max),
    label = "Bonferroni",
    hjust = 1.08,
    vjust = -0.5,
    size = 3.0,
    color = bonferroni_color
  ) +
  geom_label(
    data = q_m,
    aes(x = pos_cum, y = label_y, label = qtn_label),
    color = qtn_label_color,
    fill = "white",
    fontface = "bold",
    size = 2.15,
    linewidth = 0,
    label.padding = unit(0.05, "lines")
  ) +
  scale_color_manual(values = chr_colors_m, guide = "none") +
  scale_x_continuous(
    breaks = chr_meta_m$mid,
    labels = chr_meta_m$Chromosome,
    expand = expansion(mult = c(0.005, 0.005))
  ) +
  scale_y_continuous(
    limits = c(0, manhattan_y_max),
    breaks = seq(0, manhattan_y_max, by = 2.5),
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    title = "LMM Manhattan plot",
    subtitle = "Cassava combined ADE scenario",
    x = "Chromosome",
    y = expression(-log[10](italic(P)))
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.line = element_line(color = "black", linewidth = 0.55),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(color = "black"),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 15),
    plot.subtitle = element_text(hjust = 0.5, color = "grey30")
  )

ggsave(file.path(out_dir, "02_manhattan_cassava_combined_ADE.pdf"), p_manhattan, width = 12, height = 5.5)
ggsave(file.path(out_dir, "02_manhattan_cassava_combined_ADE.png"), p_manhattan, width = 12, height = 5.5, dpi = plot_dpi)

fwrite(man_dt, file.path(out_dir, "02_manhattan_data.csv"))

## ============================================================
## Plot 3: SMRF empirical null distribution -- corrected right tail
## ============================================================

pick_perm_stat_col <- function(dt) {
  nms <- names(dt)
  numeric_cols <- nms[vapply(dt, is.numeric, logical(1))]

  numeric_cols <- numeric_cols[
    !grepl("perm_id|permutation|iter|iteration|rep|replicate|seed|id$", numeric_cols, ignore.case = TRUE)
  ]

  preferred <- numeric_cols[
    grepl("stat|test|delta|gain|improve|improvement|mse|score", numeric_cols, ignore.case = TRUE)
  ]

  if (length(preferred) > 0) return(preferred[1])
  if (length(numeric_cols) > 0) return(numeric_cols[1])

  stop("No usable numeric statistic column in perm_distribution.csv")
}

pick_observed_stat <- function(perm_sum) {
  nms <- names(perm_sum)
  numeric_cols <- nms[vapply(perm_sum, is.numeric, logical(1))]

  preferred <- numeric_cols[
    grepl("observed|obs|test_stat|statistic|stat|delta|gain|improve|improvement", numeric_cols, ignore.case = TRUE) &
      !grepl("p_value|pval|empirical|perm|nperm|B$|replicate|seed|id$", numeric_cols, ignore.case = TRUE)
  ]

  if (length(preferred) > 0) {
    return(list(value = as.numeric(perm_sum[[preferred[1]]][1]), col = preferred[1]))
  }

  stop("Could not identify observed statistic in perm_summary.csv")
}

perm_dist_file <- file.path(smrf_dir, "rep_001", "perm_distribution.csv")
perm_summary_file <- file.path(smrf_dir, "rep_001", "perm_summary.csv")

if (file.exists(perm_dist_file) && file.exists(perm_summary_file)) {
  perm_dt <- fread(perm_dist_file)
  perm_sum <- fread(perm_summary_file)

  stat_col <- pick_perm_stat_col(perm_dt)
  obs_info <- pick_observed_stat(perm_sum)

  perm_values <- as.numeric(perm_dt[[stat_col]])
  perm_values <- perm_values[is.finite(perm_values)]

  observed_stat <- as.numeric(obs_info$value)

  if (!is.finite(observed_stat)) {
    stop("Observed statistic is not finite. Column used: ", obs_info$col)
  }

  B <- length(perm_values)

  right_tail_p <- (sum(perm_values >= observed_stat, na.rm = TRUE) + 1) / (B + 1)
  right_tail_critical <- as.numeric(quantile(perm_values, probs = 0.95, na.rm = TRUE, type = 1))

  null_summary_out <- data.table(
    statistic_column_used = stat_col,
    observed_column_used = obs_info$col,
    B = B,
    observed_statistic = observed_stat,
    right_tail_critical_95 = right_tail_critical,
    right_tail_empirical_p = right_tail_p,
    observed_greater_than_95pct = observed_stat >= right_tail_critical
  )

  fwrite(null_summary_out, file.path(out_dir, "03_smrf_empirical_null_right_tail_summary.csv"))

  x_range <- range(c(perm_values, observed_stat, right_tail_critical), finite = TRUE)

  p_null <- ggplot(data.table(stat = perm_values), aes(x = stat)) +
    geom_histogram(
      bins = 25,
      color = "white",
      fill = "#0077B6",
      linewidth = 0.25,
      alpha = 0.85
    ) +
    geom_vline(
      xintercept = right_tail_critical,
      color = "#003049",
      linetype = "dashed",
      linewidth = 0.9
    ) +
    geom_vline(
      xintercept = observed_stat,
      color = "#D81B60",
      linetype = "dotted",
      linewidth = 1.0
    ) +
    annotate(
      "text",
      x = right_tail_critical,
      y = Inf,
      label = "95th percentile",
      hjust = -0.05,
      vjust = 2.15,
      size = 3.1,
      fontface = "bold",
      color = "#003049"
    ) +
    annotate(
      "text",
      x = observed_stat,
      y = Inf,
      label = paste0("Observed\nright-tail P = ", signif(right_tail_p, 3)),
      hjust = ifelse(observed_stat < mean(x_range), -0.05, 1.05),
      vjust = 1.05,
      size = 3.1,
      fontface = "bold",
      color = "#D81B60"
    ) +
    labs(
      title = "SMRF empirical null distribution",
      subtitle = "Cassava combined ADE scenario",
      x = "Permuted SMRF test statistic",
      y = "Permutation count"
    ) +
    coord_cartesian(xlim = x_range) +
    theme_classic(base_size = 12) +
    theme(
      axis.line = element_line(color = "black", linewidth = 0.55),
      axis.title = element_text(face = "bold"),
      axis.text = element_text(color = "black"),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 15),
      plot.subtitle = element_text(hjust = 0.5, color = "grey30")
    )

  ggsave(file.path(out_dir, "03_smrf_empirical_null_cassava_combined_ADE.pdf"), p_null, width = 7.4, height = 5.2)
  ggsave(file.path(out_dir, "03_smrf_empirical_null_cassava_combined_ADE.png"), p_null, width = 7.4, height = 5.2, dpi = plot_dpi)
} else {
  warning("Permutation files not found. Skipping empirical null plot.")
}

## ============================================================
## Plot 4: True-positive detection by architecture
## ============================================================

get_architecture_tp_by_rep <- function(hits, qtn_dt, replicate_id, method_name, detection_type) {
  if (detection_type == "Exact") {
    q_detect <- detect_exact_qtns(hits, qtn_dt)
  } else if (detection_type == "Window") {
    q_detect <- detect_window_qtns(hits, qtn_dt, window_bp)
  } else {
    stop("Unknown detection_type")
  }

  q_detect[
    ,
    .(
      n_qtn = .N,
      n_detected = sum(detected, na.rm = TRUE),
      any_detected = any(detected, na.rm = TRUE)
    ),
    by = architecture
  ][
    ,
    `:=`(
      replicate = replicate_id,
      Method = method_name,
      detection_type = detection_type
    )
  ]
}

load_smrf_tp_by_architecture <- function(index, qtn_dt) {
  out <- list()

  for (i in seq_len(nrow(index))) {
    fi <- tryCatch(load_smrf_fi(index$fi_file[i]), error = function(e) NULL)
    if (is.null(fi) || nrow(fi) == 0) next

    hits <- fi[FI > 0, .(SNP, Chromosome, Position)]

    out[[paste0(index$replicate[i], "_window")]] <- get_architecture_tp_by_rep(
      hits = hits,
      qtn_dt = qtn_dt,
      replicate_id = index$replicate[i],
      method_name = "SMRF",
      detection_type = "Window"
    )

    out[[paste0(index$replicate[i], "_exact")]] <- get_architecture_tp_by_rep(
      hits = hits,
      qtn_dt = qtn_dt,
      replicate_id = index$replicate[i],
      method_name = "SMRF",
      detection_type = "Exact"
    )
  }

  rbindlist(out, fill = TRUE)
}

load_lmm_tp_by_architecture <- function(index, qtn_dt) {
  out <- list()

  for (i in seq_len(nrow(index))) {
    dt <- tryCatch(load_gemma_assoc(index$assoc_file[i]), error = function(e) NULL)
    if (is.null(dt) || nrow(dt) == 0) next

    threshold <- alpha / nrow(dt)
    hits <- dt[P <= threshold, .(SNP, Chromosome, Position)]

    out[[paste0(index$replicate[i], "_window")]] <- get_architecture_tp_by_rep(
      hits = hits,
      qtn_dt = qtn_dt,
      replicate_id = index$replicate[i],
      method_name = "LMM",
      detection_type = "Window"
    )

    out[[paste0(index$replicate[i], "_exact")]] <- get_architecture_tp_by_rep(
      hits = hits,
      qtn_dt = qtn_dt,
      replicate_id = index$replicate[i],
      method_name = "LMM",
      detection_type = "Exact"
    )
  }

  rbindlist(out, fill = TRUE)
}

smrf_tp_arch <- load_smrf_tp_by_architecture(smrf_index, qtn_dt)
lmm_tp_arch <- load_lmm_tp_by_architecture(gemma_index, qtn_dt)

tp_by_rep_arch <- rbindlist(list(lmm_tp_arch, smrf_tp_arch), fill = TRUE)

fwrite(tp_by_rep_arch, file.path(out_dir, "04_true_positive_by_replicate_architecture_exact_and_window.csv"))

## Main figure uses Window only, because that is the biologically interpretable localization criterion.
tp_window <- tp_by_rep_arch[detection_type == "Window"]

panelA <- tp_window[
  ,
  .(
    successes = sum(any_detected, na.rm = TRUE),
    total = .N
  ),
  by = .(architecture, Method)
]

panelA[, detection_rate := successes / total]
panelA[, `:=`(lower = NA_real_, upper = NA_real_)]

for (i in seq_len(nrow(panelA))) {
  ci <- get_binom_ci(panelA$successes[i], panelA$total[i])
  panelA$lower[i] <- ci[1]
  panelA$upper[i] <- ci[2]
}

panelB <- tp_window[
  ,
  .(
    successes = sum(n_detected, na.rm = TRUE),
    total = sum(n_qtn, na.rm = TRUE)
  ),
  by = .(architecture, Method)
]

panelB[, detection_rate := successes / total]
panelB[, `:=`(lower = NA_real_, upper = NA_real_)]

for (i in seq_len(nrow(panelB))) {
  ci <- get_binom_ci(panelB$successes[i], panelB$total[i])
  panelB$lower[i] <- ci[1]
  panelB$upper[i] <- ci[2]
}

architecture_levels <- c("Additive", "Dominance", "Epistatic")

panelA[, architecture := factor(architecture, levels = architecture_levels)]
panelB[, architecture := factor(architecture, levels = architecture_levels)]
panelA[, Method := factor(Method, levels = c("LMM", "SMRF"))]
panelB[, Method := factor(Method, levels = c("LMM", "SMRF"))]

panelA[, label_y := pmin(pmax(upper + 0.025, detection_rate + 0.045), 0.985)]
panelB[, label_y := pmin(pmax(upper + 0.025, detection_rate + 0.045), 0.985)]

fwrite(panelA, file.path(out_dir, "04_true_positive_panelA_window_by_architecture.csv"))
fwrite(panelB, file.path(out_dir, "04_true_positive_panelB_window_by_architecture.csv"))

build_tp_panel <- function(dt, title, ylabel) {
  ggplot(dt, aes(x = architecture, y = detection_rate, fill = Method)) +
    geom_col(
      position = position_dodge(width = 0.72),
      width = 0.64,
      color = "black",
      linewidth = 0.25
    ) +
    geom_errorbar(
      aes(ymin = lower, ymax = upper),
      position = position_dodge(width = 0.72),
      width = 0.16,
      linewidth = 0.45
    ) +
    geom_text(
      aes(y = label_y, label = sprintf("%.2f", detection_rate)),
      position = position_dodge(width = 0.72),
      fontface = "bold",
      size = 3.15
    ) +
    scale_fill_manual(values = method_colors, name = NULL) +
    scale_y_continuous(
      limits = c(0, 1.03),
      breaks = seq(0, 1, by = 0.2),
      expand = expansion(mult = c(0, 0))
    ) +
    labs(title = title, x = NULL, y = ylabel) +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 13),
      axis.text.x = element_text(face = "bold", color = "black", size = 10.5),
      axis.text.y = element_text(color = "black"),
      axis.title = element_text(face = "bold"),
      axis.line = element_line(color = "black", linewidth = 0.5),
      panel.grid.major.y = element_line(color = "grey90", linewidth = 0.3),
      panel.grid.major.x = element_blank(),
      legend.position = "top"
    )
}

pA <- build_tp_panel(
  panelA,
  "Replicates with at least one true positive",
  "Replicate-level detection rate"
)

pB <- build_tp_panel(
  panelB,
  "Mean QTN-level detection rate",
  "QTN-level detection rate"
)

p_tp <- (
  pA + pB + plot_layout(widths = c(1, 1), guides = "collect")
) +
  plot_annotation(
    title = "True-positive detection by genetic architecture",
    subtitle = "Cassava combined ADE scenario; window detection used ±1 Mb around each simulated QTN",
    tag_levels = "A",
    theme = theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
      plot.subtitle = element_text(hjust = 0.5, color = "grey30"),
      plot.tag = element_text(face = "bold", size = 15)
    )
  ) &
  theme(legend.position = "top")

ggsave(file.path(out_dir, "04_true_positive_detection_cassava_combined_ADE.pdf"), p_tp, width = 13.5, height = 6.2)
ggsave(file.path(out_dir, "04_true_positive_detection_cassava_combined_ADE.png"), p_tp, width = 13.5, height = 6.2, dpi = plot_dpi)

## ============================================================
## Done
## ============================================================

status <- data.table(
  scenario = scenario_id,
  smrf_dir = smrf_dir,
  gemma_dir = gemma_dir,
  qtn_dir = qtn_dir,
  output_dir = out_dir,
  smrf_reps = nrow(smrf_index),
  gemma_reps = nrow(gemma_index),
  common_reps = length(common_reps),
  representative_rep = selected_rep,
  n_unique_qtn_positions = nrow(qtn_dt)
)

fwrite(status, file.path(out_dir, "cassava_combined_ADE_4plots_status.csv"))

cat("\n===== DONE: cassava combined ADE corrected 4 plots =====\n")
print(status)

cat("\nOutput directory:\n")
cat(out_dir, "\n")
