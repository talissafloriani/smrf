## ============================================================
## AMES / MAIZE WEAK ADDITIVE LD-WINDOW PLOTS
## SMRF + GEMMA
## ============================================================

.libPaths(c("~/smrf_project/Rlibs", .libPaths()))

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(grid)
})

root_dir <- "/u/talissa2/smrf_project"

alpha <- 0.05
window_bp <- 1000000L

plot_width <- 12
plot_height <- 5.5
plot_dpi <- 600

wifi_y_max <- 1.0
manhattan_y_max <- 15

out_root <- file.path(
  root_dir,
  "results",
  "ames_weak_additive_ld_plots"
)

dir.create(out_root, recursive = TRUE, showWarnings = FALSE)

## ============================================================
## QTN TABLE -- AMES WEAK ADDITIVE
## ============================================================

qtn_dt <- data.table(
  qtn_label = c("QTN 1", "QTN 2"),
  SNP = c("S5_64116446", "S3_46131131"),
  Chromosome = c("5", "3"),
  Position = c(64116446, 46131131),
  MAF = c(0.0031, 0.0049),
  h2 = c(0.10, 0.10),
  effect = c(0.1000, 0.0100)
)

## ============================================================
## COLORS
## ============================================================

chr_color_1 <- "#2F6BFF"
chr_color_2 <- "#F28E6B"

significant_color <- "#D81B60"

qtn_line_color <- "#22B8CF"
qtn_label_color <- "#0077B6"
bonferroni_color <- "#4A4A4A"

tp_colors <- c(
  "LMM\nWindow\nSig." = "#E76F51",
  "LMM\nExact\nSig." = "#F4A261",
  "SMRF\nWindow\nLoc." = "#3A86FF",
  "SMRF\nExact\nLoc." = "#0077B6"
)

ld_levels <- data.table(
  ld_label = c("0p1", "0p3", "0p5", "0p7"),
  ld_text = c("r² ≥ 0.1", "r² ≥ 0.3", "r² ≥ 0.5", "r² ≥ 0.7"),
  ld_numeric = c(0.1, 0.3, 0.5, 0.7)
)

## ============================================================
## HELPERS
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
    ".*rep_0*([0-9]+).*",
    ".*rep0*([0-9]+).*",
    ".*Rep_0*([0-9]+).*",
    ".*Rep0*([0-9]+).*"
  )

  for (pat in patterns) {
    out <- sub(pat, "\\1", x)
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

  if (any(idx_s)) {
    chr[idx_s] <- sub(
      "^S([0-9]+)_[0-9]+$",
      "\\1",
      marker_vector[idx_s],
      ignore.case = TRUE
    )

    pos[idx_s] <- suppressWarnings(
      as.numeric(
        sub(
          "^S[0-9]+_([0-9]+)$",
          "\\1",
          marker_vector[idx_s],
          ignore.case = TRUE
        )
      )
    )
  }

  data.table(
    SNP = marker_vector,
    Chromosome = chr,
    Position = pos
  )
}

build_chr_metadata <- function(dt) {
  chr_meta <- dt[
    !is.na(Chromosome) & is.finite(Position),
    .(
      chr_len = max(Position, na.rm = TRUE)
    ),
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

assign_qtn_label_levels <- function(
    qtn_plot_dt,
    genome_width,
    max_levels = 3L,
    proximity_fraction = 0.045
) {
  q <- copy(qtn_plot_dt)

  if (nrow(q) == 0) {
    q[, label_level := integer()]
    return(q)
  }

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

    if (is.na(available_level)) {
      available_level <- which.min(last_position_by_level)
    }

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

  out[, detected := vapply(
    seq_len(.N),
    function(i) {
      any(
        hits$Chromosome == as.character(out$Chromosome[i]) &
          hits$Position == as.numeric(out$Position[i]),
        na.rm = TRUE
      )
    },
    logical(1)
  )]

  out
}

detect_window_qtns <- function(hits, qtn_dt, window_bp = 1000000) {
  out <- copy(qtn_dt)

  if (is.null(hits) || nrow(hits) == 0) {
    out[, detected := FALSE]
    return(out)
  }

  hits[, Chromosome := as.character(Chromosome)]
  hits[, Position := as.numeric(Position)]

  out[, detected := vapply(
    seq_len(.N),
    function(i) {
      any(
        hits$Chromosome == as.character(out$Chromosome[i]) &
          abs(hits$Position - as.numeric(out$Position[i])) <= window_bp,
        na.rm = TRUE
      )
    },
    logical(1)
  )]

  out
}

get_binom_ci <- function(successes, total) {
  if (!is.finite(total) || total <= 0) {
    return(c(NA_real_, NA_real_))
  }

  binom.test(successes, total)$conf.int
}

## ============================================================
## FILE DISCOVERY -- AMES ONLY
## ============================================================

find_smrf_files_for_ld <- function(ld_label) {
  files <- list.files(
    root_dir,
    pattern = "^feature_importance.*\\.csv$",
    recursive = TRUE,
    full.names = TRUE,
    ignore.case = TRUE
  )

  files <- files[
    grepl("weak_additive|scenario_weak_additive", files, ignore.case = TRUE) &
      grepl(paste0("r2_", ld_label, "|r2", ld_label, "|", ld_label), files, ignore.case = TRUE) &
      !grepl("cassava", files, ignore.case = TRUE)
  ]

  if (length(files) == 0) {
    return(data.table())
  }

  index <- data.table(fi_file = files)

  index[, replicate := vapply(fi_file, extract_rep_id, integer(1))]
  index <- index[!is.na(replicate)]

  index[, mtime := file.info(fi_file)$mtime]
  setorder(index, replicate, -mtime)

  index <- index[, .SD[1], by = replicate]

  index
}

find_gemma_files_for_ld <- function(ld_label) {
  files <- list.files(
    root_dir,
    pattern = "\\.assoc\\.txt$",
    recursive = TRUE,
    full.names = TRUE,
    ignore.case = TRUE
  )

  files <- files[
    grepl("weak_additive|scenario_weak_additive", files, ignore.case = TRUE) &
      grepl(paste0("r2_", ld_label, "|r2", ld_label, "|", ld_label), files, ignore.case = TRUE) &
      !grepl("cassava", files, ignore.case = TRUE)
  ]

  if (length(files) == 0) {
    return(data.table())
  }

  index <- data.table(assoc_file = files)

  index[, replicate := vapply(assoc_file, extract_rep_id, integer(1))]
  index <- index[!is.na(replicate)]

  setorder(index, replicate, assoc_file)
  index <- index[, .SD[1], by = replicate]

  index
}

## ============================================================
## LOADERS
## ============================================================

load_smrf_fi <- function(fi_file) {
  raw <- fread(fi_file)

  snp_col <- choose_col(
    names(raw),
    c("SNP", "marker", "rs", "rs#", "snp_id")
  )

  fi_col <- choose_col(
    names(raw),
    c("Importance", "feature_importance", "FI")
  )

  if (is.na(snp_col)) {
    stop("Could not identify SNP column in ", fi_file)
  }

  if (is.na(fi_col)) {
    numeric_cols <- names(raw)[vapply(raw, is.numeric, logical(1))]
    if (length(numeric_cols) == 0) {
      stop("Could not identify FI column in ", fi_file)
    }
    fi_col <- numeric_cols[1]
  }

  dt <- data.table(
    SNP = as.character(raw[[snp_col]]),
    FI_raw = suppressWarnings(as.numeric(raw[[fi_col]]))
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
    cat("Columns in failing GEMMA file:\n")
    print(names(raw))
    stop("Could not identify GEMMA columns in ", assoc_file)
  }

  dt <- data.table(
    SNP = as.character(raw[[snp_col]]),
    Chromosome = as.character(raw[[chr_col]]),
    Position = suppressWarnings(as.numeric(raw[[pos_col]])),
    P = suppressWarnings(as.numeric(raw[[p_col]]))
  )

  dt[, Chromosome := gsub("^chr", "", Chromosome, ignore.case = TRUE)]
  dt[, Chromosome := gsub("^S", "", Chromosome, ignore.case = TRUE)]

  dt <- dt[
    !is.na(Chromosome) &
      is.finite(Position) &
      is.finite(P) &
      P > 0 &
      P <= 1
  ]

  dt
}

## ============================================================
## PLOT FUNCTIONS
## ============================================================

build_wifi_data <- function(fi_dt, assoc_dt) {
  baseline <- unique(
    assoc_dt[, .(SNP, Chromosome, Position)]
  )

  fi_map <- fi_dt[
    ,
    .(
      FI = max(FI, na.rm = TRUE)
    ),
    by = .(Chromosome, Position)
  ]

  dt <- merge(
    baseline,
    fi_map,
    by = c("Chromosome", "Position"),
    all.x = TRUE,
    sort = FALSE
  )

  dt[is.na(FI), FI := 0]

  chr_meta <- build_chr_metadata(dt)

  dt <- merge(
    dt,
    chr_meta[, .(Chromosome, offset)],
    by = "Chromosome",
    all.x = TRUE,
    sort = FALSE
  )

  dt[, pos_cum := Position + offset]

  list(data = dt, chr_metadata = chr_meta)
}

make_wifi_plot <- function(wifi_dt, chr_metadata, qtn_dt, label, output_dir) {
  chr_levels <- chr_metadata$Chromosome

  chr_colors <- setNames(
    rep(c(chr_color_1, chr_color_2), length.out = length(chr_levels)),
    chr_levels
  )

  wifi_dt[, Chromosome_factor := factor(Chromosome, levels = chr_levels)]

  q <- prepare_qtn_positions(qtn_dt, chr_metadata)
  q <- q[!is.na(pos_cum)]

  genome_width <- max(chr_metadata$offset + chr_metadata$chr_len, na.rm = TRUE)

  q <- assign_qtn_label_levels(q, genome_width)

  heights <- c(0.965, 0.890, 0.815) * wifi_y_max
  q[, label_y := heights[pmin(label_level, length(heights))]]

  p <- ggplot() +
    geom_vline(
      data = q,
      aes(xintercept = pos_cum),
      color = qtn_line_color,
      linetype = "dashed",
      linewidth = 0.7
    ) +
    geom_point(
      data = wifi_dt,
      aes(
        x = pos_cum,
        y = pmin(FI, wifi_y_max),
        color = Chromosome_factor
      ),
      size = 0.70,
      alpha = 0.72
    ) +
    geom_label(
      data = q,
      aes(x = pos_cum, y = label_y, label = qtn_label),
      color = qtn_label_color,
      fill = "white",
      fontface = "bold",
      size = 2.65,
      linewidth = 0,
      label.padding = unit(0.08, "lines")
    ) +
    scale_color_manual(values = chr_colors, guide = "none") +
    scale_x_continuous(
      breaks = chr_metadata$mid,
      labels = chr_metadata$Chromosome,
      expand = expansion(mult = c(0.005, 0.005))
    ) +
    scale_y_continuous(
      limits = c(0, wifi_y_max),
      breaks = seq(0, 1, by = 0.2),
      expand = expansion(mult = c(0, 0.02))
    ) +
    labs(
      title = paste0("SMRF Genome-WiFi - Ames weak additive; ", label),
      x = "Chromosome",
      y = "Feature importance"
    ) +
    theme_classic(base_size = 12) +
    theme(
      axis.line = element_line(color = "black", linewidth = 0.55),
      axis.title = element_text(face = "bold"),
      axis.text = element_text(color = "black"),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 15),
      legend.position = "none"
    )

  ggsave(file.path(output_dir, "genome_wifi.png"), p, width = plot_width, height = plot_height, dpi = plot_dpi)
  ggsave(file.path(output_dir, "genome_wifi.pdf"), p, width = plot_width, height = plot_height)

  fwrite(wifi_dt, file.path(output_dir, "genome_wifi_data.csv"))
  fwrite(q, file.path(output_dir, "genome_wifi_qtn_labels.csv"))

  p
}

make_manhattan_plot <- function(assoc_dt, qtn_dt, label, output_dir) {
  chr_meta <- build_chr_metadata(assoc_dt)

  dt <- merge(
    assoc_dt,
    chr_meta[, .(Chromosome, offset)],
    by = "Chromosome",
    all.x = TRUE,
    sort = FALSE
  )

  dt[, pos_cum := Position + offset]
  dt[, logP := -log10(P)]
  dt[, logP_plot := pmin(logP, manhattan_y_max)]

  bonf_p <- alpha / nrow(dt)
  bonf_y <- -log10(bonf_p)

  dt[, significant := P <= bonf_p]

  q <- prepare_qtn_positions(qtn_dt, chr_meta)
  q <- q[!is.na(pos_cum)]

  genome_width <- max(chr_meta$offset + chr_meta$chr_len, na.rm = TRUE)

  q <- assign_qtn_label_levels(q, genome_width)

  label_heights <- c(14.35, 13.65, 12.95)
  q[, label_y := label_heights[pmin(label_level, length(label_heights))]]

  chr_levels <- chr_meta$Chromosome

  chr_colors <- setNames(
    rep(c(chr_color_1, chr_color_2), length.out = length(chr_levels)),
    chr_levels
  )

  dt[, Chromosome_factor := factor(Chromosome, levels = chr_levels)]

  p <- ggplot() +
    geom_vline(
      data = q,
      aes(xintercept = pos_cum),
      color = qtn_line_color,
      linetype = "dashed",
      linewidth = 0.7
    ) +
    geom_point(
      data = dt[significant == FALSE],
      aes(x = pos_cum, y = logP_plot, color = Chromosome_factor),
      size = 0.8,
      alpha = 0.72
    ) +
    geom_point(
      data = dt[significant == TRUE],
      aes(x = pos_cum, y = logP_plot),
      color = significant_color,
      size = 1.25,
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
      size = 3.1,
      color = bonferroni_color
    ) +
    geom_label(
      data = q,
      aes(x = pos_cum, y = label_y, label = qtn_label),
      color = qtn_label_color,
      fill = "white",
      fontface = "bold",
      size = 2.65,
      linewidth = 0,
      label.padding = unit(0.08, "lines")
    ) +
    scale_color_manual(values = chr_colors, guide = "none") +
    scale_x_continuous(
      breaks = chr_meta$mid,
      labels = chr_meta$Chromosome,
      expand = expansion(mult = c(0.005, 0.005))
    ) +
    scale_y_continuous(
      limits = c(0, manhattan_y_max),
      breaks = seq(0, manhattan_y_max, by = 2.5),
      expand = expansion(mult = c(0, 0.02))
    ) +
    labs(
      title = paste0("LMM Manhattan - Ames weak additive; ", label),
      x = "Chromosome",
      y = expression(-log[10](italic(P)))
    ) +
    theme_classic(base_size = 12) +
    theme(
      axis.line = element_line(color = "black", linewidth = 0.55),
      axis.title = element_text(face = "bold"),
      axis.text = element_text(color = "black"),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 15),
      legend.position = "none"
    )

  ggsave(file.path(output_dir, "manhattan.png"), p, width = plot_width, height = plot_height, dpi = plot_dpi)
  ggsave(file.path(output_dir, "manhattan.pdf"), p, width = plot_width, height = plot_height)

  fwrite(dt, file.path(output_dir, "manhattan_data.csv"))
  fwrite(q, file.path(output_dir, "manhattan_qtn_labels.csv"))

  p
}

load_smrf_tp <- function(index, qtn_dt) {
  out <- list()

  for (i in seq_len(nrow(index))) {
    fi <- tryCatch(load_smrf_fi(index$fi_file[i]), error = function(e) NULL)

    if (is.null(fi) || nrow(fi) == 0) next

    hits <- fi[
      FI > 0,
      .(SNP, Chromosome, Position)
    ]

    exact <- detect_exact_qtns(hits, qtn_dt)
    window <- detect_window_qtns(hits, qtn_dt, window_bp)

    out[[as.character(index$replicate[i])]] <- data.table(
      replicate = index$replicate[i],
      n_tp_exact = sum(exact$detected, na.rm = TRUE),
      n_tp_window = sum(window$detected, na.rm = TRUE),
      rep_tp_exact = any(exact$detected),
      rep_tp_window = any(window$detected)
    )
  }

  result <- rbindlist(out, fill = TRUE)

  if (nrow(result) > 0) {
    setorder(result, replicate)
    result <- unique(result, by = "replicate")
  }

  result
}

load_lmm_tp <- function(index, qtn_dt) {
  out <- list()

  for (i in seq_len(nrow(index))) {
    dt <- tryCatch(load_gemma_assoc(index$assoc_file[i]), error = function(e) NULL)

    if (is.null(dt) || nrow(dt) == 0) next

    threshold <- alpha / nrow(dt)

    hits <- dt[
      P <= threshold,
      .(SNP, Chromosome, Position)
    ]

    exact <- detect_exact_qtns(hits, qtn_dt)
    window <- detect_window_qtns(hits, qtn_dt, window_bp)

    out[[as.character(index$replicate[i])]] <- data.table(
      replicate = index$replicate[i],
      n_tp_exact = sum(exact$detected, na.rm = TRUE),
      n_tp_window = sum(window$detected, na.rm = TRUE),
      rep_tp_exact = any(exact$detected),
      rep_tp_window = any(window$detected)
    )
  }

  result <- rbindlist(out, fill = TRUE)

  if (nrow(result) > 0) {
    setorder(result, replicate)
    result <- unique(result, by = "replicate")
  }

  result
}

make_tp_plot_one_ld <- function(smrf_tp, lmm_tp, ld_text, output_dir) {
  n_qtn <- nrow(qtn_dt)

  panelA <- data.table(
    Method = names(tp_colors),
    successes = c(
      sum(lmm_tp$rep_tp_window, na.rm = TRUE),
      sum(lmm_tp$rep_tp_exact, na.rm = TRUE),
      sum(smrf_tp$rep_tp_window, na.rm = TRUE),
      sum(smrf_tp$rep_tp_exact, na.rm = TRUE)
    ),
    total = c(
      nrow(lmm_tp),
      nrow(lmm_tp),
      nrow(smrf_tp),
      nrow(smrf_tp)
    )
  )

  panelA[, detection_rate := successes / total]
  panelA[, `:=`(lower = detection_rate, upper = detection_rate)]

  for (i in seq_len(nrow(panelA))) {
    ci <- get_binom_ci(panelA$successes[i], panelA$total[i])
    panelA$lower[i] <- ci[1]
    panelA$upper[i] <- ci[2]
  }

  panelB <- data.table(
    Method = names(tp_colors),
    successes = c(
      sum(lmm_tp$n_tp_window, na.rm = TRUE),
      sum(lmm_tp$n_tp_exact, na.rm = TRUE),
      sum(smrf_tp$n_tp_window, na.rm = TRUE),
      sum(smrf_tp$n_tp_exact, na.rm = TRUE)
    ),
    total = c(
      nrow(lmm_tp) * n_qtn,
      nrow(lmm_tp) * n_qtn,
      nrow(smrf_tp) * n_qtn,
      nrow(smrf_tp) * n_qtn
    )
  )

  panelB[, detection_rate := successes / total]
  panelB[, `:=`(lower = detection_rate, upper = detection_rate)]

  for (i in seq_len(nrow(panelB))) {
    ci <- get_binom_ci(panelB$successes[i], panelB$total[i])
    panelB$lower[i] <- ci[1]
    panelB$upper[i] <- ci[2]
  }

  method_levels <- names(tp_colors)

  panelA[, Method := factor(Method, levels = method_levels)]
  panelB[, Method := factor(Method, levels = method_levels)]

  panelA[, label_y := pmin(pmax(upper + 0.025, detection_rate + 0.045), 0.985)]
  panelB[, label_y := pmin(pmax(upper + 0.025, detection_rate + 0.045), 0.985)]

  build_panel <- function(dt, title, ylabel) {
    ggplot(
      dt,
      aes(x = Method, y = detection_rate, fill = Method)
    ) +
      geom_col(width = 0.70, color = "black", linewidth = 0.25) +
      geom_errorbar(
        aes(ymin = lower, ymax = upper),
        width = 0.16,
        linewidth = 0.45
      ) +
      geom_text(
        aes(y = label_y, label = sprintf("%.2f", detection_rate)),
        fontface = "bold",
        size = 3.2
      ) +
      scale_fill_manual(values = tp_colors, guide = "none") +
      scale_y_continuous(
        limits = c(0, 1.03),
        breaks = seq(0, 1, by = 0.2),
        expand = expansion(mult = c(0, 0))
      ) +
      labs(title = title, x = NULL, y = ylabel) +
      theme_classic(base_size = 12) +
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        axis.text.x = element_text(face = "bold", size = 9),
        axis.text.y = element_text(color = "black"),
        axis.line = element_line(color = "black", linewidth = 0.5),
        panel.grid.major.y = element_line(color = "grey90", linewidth = 0.3),
        panel.grid.major.x = element_blank(),
        panel.grid.minor = element_blank()
      )
  }

  pA <- build_panel(
    panelA,
    "Replicates with at least one true positive",
    "Replicate-level detection rate"
  )

  pB <- build_panel(
    panelB,
    "Mean QTN-level detection rate",
    "QTN-level detection rate"
  )

  final <- (
    pA +
      pB +
      plot_layout(widths = c(1, 1))
  ) +
    plot_annotation(
      title = "True-positive detection performance",
      subtitle = paste0(
        "Ames weak additive; LD window ",
        ld_text,
        "; window-based detection used ±1 Mb around each simulated QTN"
      ),
      tag_levels = "A",
      theme = theme(
        plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
        plot.subtitle = element_text(hjust = 0.5, color = "grey30"),
        plot.tag = element_text(face = "bold", size = 15)
      )
    )

  ggsave(file.path(output_dir, "true_positive_detection.png"), final, width = 14.5, height = 6.2, dpi = plot_dpi)
  ggsave(file.path(output_dir, "true_positive_detection.pdf"), final, width = 14.5, height = 6.2)

  fwrite(panelA, file.path(output_dir, "true_positive_panelA.csv"))
  fwrite(panelB, file.path(output_dir, "true_positive_panelB.csv"))

  list(plot = final, panelA = panelA, panelB = panelB)
}

select_representative_rep <- function(smrf_index, gemma_index) {
  common_reps <- intersect(smrf_index$replicate, gemma_index$replicate)

  if (length(common_reps) == 0) {
    stop("No common SMRF/GEMMA replicates.")
  }

  ranking_list <- list()

  for (rep_i in common_reps) {
    fi_file <- smrf_index[replicate == rep_i, fi_file][1]

    dt <- tryCatch(load_smrf_fi(fi_file), error = function(e) NULL)

    if (is.null(dt) || nrow(dt) == 0) next

    ranking_list[[as.character(rep_i)]] <- data.table(
      replicate = rep_i,
      global_max_FI = max(dt$FI, na.rm = TRUE),
      global_sum_FI = sum(dt$FI, na.rm = TRUE),
      n_nonzero = sum(dt$FI > 0, na.rm = TRUE)
    )
  }

  ranking <- rbindlist(ranking_list, fill = TRUE)

  if (nrow(ranking) == 0) {
    stop("Could not rank representative replicates.")
  }

  setorder(ranking, -global_max_FI, -global_sum_FI, -n_nonzero, replicate)

  list(
    selected_replicate = ranking$replicate[1],
    ranking = ranking
  )
}

## ============================================================
## PROCESS EACH LD THRESHOLD
## ============================================================

status <- data.table()
tp_all <- list()

for (i in seq_len(nrow(ld_levels))) {
  ld_label_i <- ld_levels$ld_label[i]
  ld_text_i <- ld_levels$ld_text[i]
  ld_numeric_i <- ld_levels$ld_numeric[i]

  cat("\n\n============================================================\n")
  cat("PROCESSING AMES WEAK ADDITIVE LD WINDOW: ", ld_text_i, "\n", sep = "")
  cat("============================================================\n")

  out_dir_i <- file.path(out_root, paste0("weak_additive_ld_r2_", ld_label_i))
  dir.create(out_dir_i, recursive = TRUE, showWarnings = FALSE)

  smrf_index <- find_smrf_files_for_ld(ld_label_i)
  gemma_index <- find_gemma_files_for_ld(ld_label_i)

  cat("SMRF FI files:", nrow(smrf_index), "\n")
  cat("GEMMA assoc files:", nrow(gemma_index), "\n")

  fwrite(smrf_index, file.path(out_dir_i, "smrf_file_index.csv"))
  fwrite(gemma_index, file.path(out_dir_i, "gemma_file_index.csv"))

  if (nrow(smrf_index) == 0 || nrow(gemma_index) == 0) {
    status <- rbind(
      status,
      data.table(
        ld_label = ld_label_i,
        ld_text = ld_text_i,
        smrf_reps = nrow(smrf_index),
        gemma_reps = nrow(gemma_index),
        representative_rep = NA_integer_,
        status = "missing_files",
        output_dir = out_dir_i
      ),
      fill = TRUE
    )
    next
  }

  common_reps <- intersect(smrf_index$replicate, gemma_index$replicate)

  smrf_index <- smrf_index[replicate %in% common_reps]
  gemma_index <- gemma_index[replicate %in% common_reps]

  rep_result <- select_representative_rep(smrf_index, gemma_index)

  selected_rep <- rep_result$selected_replicate

  cat("Common reps:", length(common_reps), "\n")
  cat("Representative replicate:", selected_rep, "\n")

  fwrite(rep_result$ranking, file.path(out_dir_i, "representative_replicate_ranking.csv"))

  fi_file <- smrf_index[replicate == selected_rep, fi_file][1]
  assoc_file <- gemma_index[replicate == selected_rep, assoc_file][1]

  fi_dt <- load_smrf_fi(fi_file)
  assoc_dt <- load_gemma_assoc(assoc_file)

  wifi_data <- build_wifi_data(fi_dt, assoc_dt)

  make_wifi_plot(
    wifi_dt = wifi_data$data,
    chr_metadata = wifi_data$chr_metadata,
    qtn_dt = qtn_dt,
    label = ld_text_i,
    output_dir = out_dir_i
  )

  make_manhattan_plot(
    assoc_dt = assoc_dt,
    qtn_dt = qtn_dt,
    label = ld_text_i,
    output_dir = out_dir_i
  )

  smrf_tp <- load_smrf_tp(smrf_index, qtn_dt)
  lmm_tp <- load_lmm_tp(gemma_index, qtn_dt)

  fwrite(smrf_tp, file.path(out_dir_i, "smrf_tp_by_replicate.csv"))
  fwrite(lmm_tp, file.path(out_dir_i, "lmm_tp_by_replicate.csv"))

  tp_result <- make_tp_plot_one_ld(
    smrf_tp = smrf_tp,
    lmm_tp = lmm_tp,
    ld_text = ld_text_i,
    output_dir = out_dir_i
  )

  panelA <- copy(tp_result$panelA)
  panelB <- copy(tp_result$panelB)

  panelA[, `:=`(
    ld_label = ld_label_i,
    ld_text = ld_text_i,
    ld_numeric = ld_numeric_i,
    panel = "replicate_level"
  )]

  panelB[, `:=`(
    ld_label = ld_label_i,
    ld_text = ld_text_i,
    ld_numeric = ld_numeric_i,
    panel = "qtn_level"
  )]

  tp_all[[ld_label_i]] <- rbind(panelA, panelB, fill = TRUE)

  status <- rbind(
    status,
    data.table(
      ld_label = ld_label_i,
      ld_text = ld_text_i,
      smrf_reps = nrow(smrf_index),
      gemma_reps = nrow(gemma_index),
      common_reps = length(common_reps),
      representative_rep = selected_rep,
      status = "success",
      output_dir = out_dir_i
    ),
    fill = TRUE
  )
}

## ============================================================
## COMBINED LD PERFORMANCE PLOT
## ============================================================

tp_combined <- rbindlist(tp_all, fill = TRUE)

if (nrow(tp_combined) > 0) {
  fwrite(tp_combined, file.path(out_root, "combined_tp_detection_by_ld_threshold.csv"))

  tp_plot_dt <- tp_combined[
    panel == "qtn_level",
    .(
      ld_numeric,
      ld_text,
      Method,
      detection_rate,
      lower,
      upper
    )
  ]

  tp_plot_dt[, Method := factor(Method, levels = names(tp_colors))]
  tp_plot_dt[, ld_text := factor(ld_text, levels = ld_levels$ld_text)]

  p_combined <- ggplot(
    tp_plot_dt,
    aes(
      x = ld_text,
      y = detection_rate,
      color = Method,
      group = Method
    )
  ) +
    geom_line(linewidth = 0.75) +
    geom_point(size = 2.4) +
    geom_errorbar(
      aes(ymin = lower, ymax = upper),
      width = 0.08,
      linewidth = 0.4,
      alpha = 0.75
    ) +
    scale_color_manual(values = tp_colors) +
    scale_y_continuous(
      limits = c(0, 1.03),
      breaks = seq(0, 1, by = 0.2),
      expand = expansion(mult = c(0, 0))
    ) +
    labs(
      title = "QTN-level detection across LD-window thresholds",
      subtitle = "Ames weak additive scenario",
      x = "LD threshold used to define marker set",
      y = "QTN-level detection rate",
      color = NULL
    ) +
    theme_classic(base_size = 12) +
    theme(
      axis.line = element_line(color = "black", linewidth = 0.55),
      axis.title = element_text(face = "bold"),
      axis.text = element_text(color = "black"),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 15),
      plot.subtitle = element_text(hjust = 0.5, color = "grey30"),
      legend.position = "bottom",
      legend.text = element_text(size = 8.8)
    )

  ggsave(
    file.path(out_root, "combined_qtn_level_detection_by_ld_threshold.png"),
    p_combined,
    width = 10.5,
    height = 6.0,
    dpi = plot_dpi
  )

  ggsave(
    file.path(out_root, "combined_qtn_level_detection_by_ld_threshold.pdf"),
    p_combined,
    width = 10.5,
    height = 6.0
  )
}

fwrite(status, file.path(out_root, "ames_weak_additive_ld_plot_status.csv"))
fwrite(qtn_dt, file.path(out_root, "ames_weak_additive_qtn_table.csv"))

cat("\n\n============================================================\n")
cat("AMES WEAK ADDITIVE LD PLOTS FINISHED\n")
cat("============================================================\n")

cat("\nStatus:\n")
print(status)

cat("\nOutput root:\n")
cat(out_root, "\n")
EOFcd ~/smrf_project

cat > docs/20_plot_ames_weak_additive_ld_windows.R <<'EOF'
## ============================================================
## AMES / MAIZE WEAK ADDITIVE LD-WINDOW PLOTS
## SMRF + GEMMA
## ============================================================

.libPaths(c("~/smrf_project/Rlibs", .libPaths()))

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(grid)
})

root_dir <- "/u/talissa2/smrf_project"

alpha <- 0.05
window_bp <- 1000000L

plot_width <- 12
plot_height <- 5.5
plot_dpi <- 600

wifi_y_max <- 1.0
manhattan_y_max <- 15

out_root <- file.path(
  root_dir,
  "results",
  "ames_weak_additive_ld_plots"
)

dir.create(out_root, recursive = TRUE, showWarnings = FALSE)

## ============================================================
## QTN TABLE -- AMES WEAK ADDITIVE
## ============================================================

qtn_dt <- data.table(
  qtn_label = c("QTN 1", "QTN 2"),
  SNP = c("S5_64116446", "S3_46131131"),
  Chromosome = c("5", "3"),
  Position = c(64116446, 46131131),
  MAF = c(0.0031, 0.0049),
  h2 = c(0.10, 0.10),
  effect = c(0.1000, 0.0100)
)

## ============================================================
## COLORS
## ============================================================

chr_color_1 <- "#2F6BFF"
chr_color_2 <- "#F28E6B"

significant_color <- "#D81B60"

qtn_line_color <- "#22B8CF"
qtn_label_color <- "#0077B6"
bonferroni_color <- "#4A4A4A"

tp_colors <- c(
  "LMM\nWindow\nSig." = "#E76F51",
  "LMM\nExact\nSig." = "#F4A261",
  "SMRF\nWindow\nLoc." = "#3A86FF",
  "SMRF\nExact\nLoc." = "#0077B6"
)

ld_levels <- data.table(
  ld_label = c("0p1", "0p3", "0p5", "0p7"),
  ld_text = c("r² ≥ 0.1", "r² ≥ 0.3", "r² ≥ 0.5", "r² ≥ 0.7"),
  ld_numeric = c(0.1, 0.3, 0.5, 0.7)
)

## ============================================================
## HELPERS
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
    ".*rep_0*([0-9]+).*",
    ".*rep0*([0-9]+).*",
    ".*Rep_0*([0-9]+).*",
    ".*Rep0*([0-9]+).*"
  )

  for (pat in patterns) {
    out <- sub(pat, "\\1", x)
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

  if (any(idx_s)) {
    chr[idx_s] <- sub(
      "^S([0-9]+)_[0-9]+$",
      "\\1",
      marker_vector[idx_s],
      ignore.case = TRUE
    )

    pos[idx_s] <- suppressWarnings(
      as.numeric(
        sub(
          "^S[0-9]+_([0-9]+)$",
          "\\1",
          marker_vector[idx_s],
          ignore.case = TRUE
        )
      )
    )
  }

  data.table(
    SNP = marker_vector,
    Chromosome = chr,
    Position = pos
  )
}

build_chr_metadata <- function(dt) {
  chr_meta <- dt[
    !is.na(Chromosome) & is.finite(Position),
    .(
      chr_len = max(Position, na.rm = TRUE)
    ),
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

assign_qtn_label_levels <- function(
    qtn_plot_dt,
    genome_width,
    max_levels = 3L,
    proximity_fraction = 0.045
) {
  q <- copy(qtn_plot_dt)

  if (nrow(q) == 0) {
    q[, label_level := integer()]
    return(q)
  }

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

    if (is.na(available_level)) {
      available_level <- which.min(last_position_by_level)
    }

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

  out[, detected := vapply(
    seq_len(.N),
    function(i) {
      any(
        hits$Chromosome == as.character(out$Chromosome[i]) &
          hits$Position == as.numeric(out$Position[i]),
        na.rm = TRUE
      )
    },
    logical(1)
  )]

  out
}

detect_window_qtns <- function(hits, qtn_dt, window_bp = 1000000) {
  out <- copy(qtn_dt)

  if (is.null(hits) || nrow(hits) == 0) {
    out[, detected := FALSE]
    return(out)
  }

  hits[, Chromosome := as.character(Chromosome)]
  hits[, Position := as.numeric(Position)]

  out[, detected := vapply(
    seq_len(.N),
    function(i) {
      any(
        hits$Chromosome == as.character(out$Chromosome[i]) &
          abs(hits$Position - as.numeric(out$Position[i])) <= window_bp,
        na.rm = TRUE
      )
    },
    logical(1)
  )]

  out
}

get_binom_ci <- function(successes, total) {
  if (!is.finite(total) || total <= 0) {
    return(c(NA_real_, NA_real_))
  }

  binom.test(successes, total)$conf.int
}

## ============================================================
## FILE DISCOVERY -- AMES ONLY
## ============================================================

find_smrf_files_for_ld <- function(ld_label) {
  files <- list.files(
    root_dir,
    pattern = "^feature_importance.*\\.csv$",
    recursive = TRUE,
    full.names = TRUE,
    ignore.case = TRUE
  )

  files <- files[
    grepl("weak_additive|scenario_weak_additive", files, ignore.case = TRUE) &
      grepl(paste0("r2_", ld_label, "|r2", ld_label, "|", ld_label), files, ignore.case = TRUE) &
      !grepl("cassava", files, ignore.case = TRUE)
  ]

  if (length(files) == 0) {
    return(data.table())
  }

  index <- data.table(fi_file = files)

  index[, replicate := vapply(fi_file, extract_rep_id, integer(1))]
  index <- index[!is.na(replicate)]

  index[, mtime := file.info(fi_file)$mtime]
  setorder(index, replicate, -mtime)

  index <- index[, .SD[1], by = replicate]

  index
}

find_gemma_files_for_ld <- function(ld_label) {
  files <- list.files(
    root_dir,
    pattern = "\\.assoc\\.txt$",
    recursive = TRUE,
    full.names = TRUE,
    ignore.case = TRUE
  )

  files <- files[
    grepl("weak_additive|scenario_weak_additive", files, ignore.case = TRUE) &
      grepl(paste0("r2_", ld_label, "|r2", ld_label, "|", ld_label), files, ignore.case = TRUE) &
      !grepl("cassava", files, ignore.case = TRUE)
  ]

  if (length(files) == 0) {
    return(data.table())
  }

  index <- data.table(assoc_file = files)

  index[, replicate := vapply(assoc_file, extract_rep_id, integer(1))]
  index <- index[!is.na(replicate)]

  setorder(index, replicate, assoc_file)
  index <- index[, .SD[1], by = replicate]

  index
}

## ============================================================
## LOADERS
## ============================================================

load_smrf_fi <- function(fi_file) {
  raw <- fread(fi_file)

  snp_col <- choose_col(
    names(raw),
    c("SNP", "marker", "rs", "rs#", "snp_id")
  )

  fi_col <- choose_col(
    names(raw),
    c("Importance", "feature_importance", "FI")
  )

  if (is.na(snp_col)) {
    stop("Could not identify SNP column in ", fi_file)
  }

  if (is.na(fi_col)) {
    numeric_cols <- names(raw)[vapply(raw, is.numeric, logical(1))]
    if (length(numeric_cols) == 0) {
      stop("Could not identify FI column in ", fi_file)
    }
    fi_col <- numeric_cols[1]
  }

  dt <- data.table(
    SNP = as.character(raw[[snp_col]]),
    FI_raw = suppressWarnings(as.numeric(raw[[fi_col]]))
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
    cat("Columns in failing GEMMA file:\n")
    print(names(raw))
    stop("Could not identify GEMMA columns in ", assoc_file)
  }

  dt <- data.table(
    SNP = as.character(raw[[snp_col]]),
    Chromosome = as.character(raw[[chr_col]]),
    Position = suppressWarnings(as.numeric(raw[[pos_col]])),
    P = suppressWarnings(as.numeric(raw[[p_col]]))
  )

  dt[, Chromosome := gsub("^chr", "", Chromosome, ignore.case = TRUE)]
  dt[, Chromosome := gsub("^S", "", Chromosome, ignore.case = TRUE)]

  dt <- dt[
    !is.na(Chromosome) &
      is.finite(Position) &
      is.finite(P) &
      P > 0 &
      P <= 1
  ]

  dt
}

## ============================================================
## PLOT FUNCTIONS
## ============================================================

build_wifi_data <- function(fi_dt, assoc_dt) {
  baseline <- unique(
    assoc_dt[, .(SNP, Chromosome, Position)]
  )

  fi_map <- fi_dt[
    ,
    .(
      FI = max(FI, na.rm = TRUE)
    ),
    by = .(Chromosome, Position)
  ]

  dt <- merge(
    baseline,
    fi_map,
    by = c("Chromosome", "Position"),
    all.x = TRUE,
    sort = FALSE
  )

  dt[is.na(FI), FI := 0]

  chr_meta <- build_chr_metadata(dt)

  dt <- merge(
    dt,
    chr_meta[, .(Chromosome, offset)],
    by = "Chromosome",
    all.x = TRUE,
    sort = FALSE
  )

  dt[, pos_cum := Position + offset]

  list(data = dt, chr_metadata = chr_meta)
}

make_wifi_plot <- function(wifi_dt, chr_metadata, qtn_dt, label, output_dir) {
  chr_levels <- chr_metadata$Chromosome

  chr_colors <- setNames(
    rep(c(chr_color_1, chr_color_2), length.out = length(chr_levels)),
    chr_levels
  )

  wifi_dt[, Chromosome_factor := factor(Chromosome, levels = chr_levels)]

  q <- prepare_qtn_positions(qtn_dt, chr_metadata)
  q <- q[!is.na(pos_cum)]

  genome_width <- max(chr_metadata$offset + chr_metadata$chr_len, na.rm = TRUE)

  q <- assign_qtn_label_levels(q, genome_width)

  heights <- c(0.965, 0.890, 0.815) * wifi_y_max
  q[, label_y := heights[pmin(label_level, length(heights))]]

  p <- ggplot() +
    geom_vline(
      data = q,
      aes(xintercept = pos_cum),
      color = qtn_line_color,
      linetype = "dashed",
      linewidth = 0.7
    ) +
    geom_point(
      data = wifi_dt,
      aes(
        x = pos_cum,
        y = pmin(FI, wifi_y_max),
        color = Chromosome_factor
      ),
      size = 0.70,
      alpha = 0.72
    ) +
    geom_label(
      data = q,
      aes(x = pos_cum, y = label_y, label = qtn_label),
      color = qtn_label_color,
      fill = "white",
      fontface = "bold",
      size = 2.65,
      linewidth = 0,
      label.padding = unit(0.08, "lines")
    ) +
    scale_color_manual(values = chr_colors, guide = "none") +
    scale_x_continuous(
      breaks = chr_metadata$mid,
      labels = chr_metadata$Chromosome,
      expand = expansion(mult = c(0.005, 0.005))
    ) +
    scale_y_continuous(
      limits = c(0, wifi_y_max),
      breaks = seq(0, 1, by = 0.2),
      expand = expansion(mult = c(0, 0.02))
    ) +
    labs(
      title = paste0("SMRF Genome-WiFi - Ames weak additive; ", label),
      x = "Chromosome",
      y = "Feature importance"
    ) +
    theme_classic(base_size = 12) +
    theme(
      axis.line = element_line(color = "black", linewidth = 0.55),
      axis.title = element_text(face = "bold"),
      axis.text = element_text(color = "black"),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 15),
      legend.position = "none"
    )

  ggsave(file.path(output_dir, "genome_wifi.png"), p, width = plot_width, height = plot_height, dpi = plot_dpi)
  ggsave(file.path(output_dir, "genome_wifi.pdf"), p, width = plot_width, height = plot_height)

  fwrite(wifi_dt, file.path(output_dir, "genome_wifi_data.csv"))
  fwrite(q, file.path(output_dir, "genome_wifi_qtn_labels.csv"))

  p
}

make_manhattan_plot <- function(assoc_dt, qtn_dt, label, output_dir) {
  chr_meta <- build_chr_metadata(assoc_dt)

  dt <- merge(
    assoc_dt,
    chr_meta[, .(Chromosome, offset)],
    by = "Chromosome",
    all.x = TRUE,
    sort = FALSE
  )

  dt[, pos_cum := Position + offset]
  dt[, logP := -log10(P)]
  dt[, logP_plot := pmin(logP, manhattan_y_max)]

  bonf_p <- alpha / nrow(dt)
  bonf_y <- -log10(bonf_p)

  dt[, significant := P <= bonf_p]

  q <- prepare_qtn_positions(qtn_dt, chr_meta)
  q <- q[!is.na(pos_cum)]

  genome_width <- max(chr_meta$offset + chr_meta$chr_len, na.rm = TRUE)

  q <- assign_qtn_label_levels(q, genome_width)

  label_heights <- c(14.35, 13.65, 12.95)
  q[, label_y := label_heights[pmin(label_level, length(label_heights))]]

  chr_levels <- chr_meta$Chromosome

  chr_colors <- setNames(
    rep(c(chr_color_1, chr_color_2), length.out = length(chr_levels)),
    chr_levels
  )

  dt[, Chromosome_factor := factor(Chromosome, levels = chr_levels)]

  p <- ggplot() +
    geom_vline(
      data = q,
      aes(xintercept = pos_cum),
      color = qtn_line_color,
      linetype = "dashed",
      linewidth = 0.7
    ) +
    geom_point(
      data = dt[significant == FALSE],
      aes(x = pos_cum, y = logP_plot, color = Chromosome_factor),
      size = 0.8,
      alpha = 0.72
    ) +
    geom_point(
      data = dt[significant == TRUE],
      aes(x = pos_cum, y = logP_plot),
      color = significant_color,
      size = 1.25,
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
      size = 3.1,
      color = bonferroni_color
    ) +
    geom_label(
      data = q,
      aes(x = pos_cum, y = label_y, label = qtn_label),
      color = qtn_label_color,
      fill = "white",
      fontface = "bold",
      size = 2.65,
      linewidth = 0,
      label.padding = unit(0.08, "lines")
    ) +
    scale_color_manual(values = chr_colors, guide = "none") +
    scale_x_continuous(
      breaks = chr_meta$mid,
      labels = chr_meta$Chromosome,
      expand = expansion(mult = c(0.005, 0.005))
    ) +
    scale_y_continuous(
      limits = c(0, manhattan_y_max),
      breaks = seq(0, manhattan_y_max, by = 2.5),
      expand = expansion(mult = c(0, 0.02))
    ) +
    labs(
      title = paste0("LMM Manhattan - Ames weak additive; ", label),
      x = "Chromosome",
      y = expression(-log[10](italic(P)))
    ) +
    theme_classic(base_size = 12) +
    theme(
      axis.line = element_line(color = "black", linewidth = 0.55),
      axis.title = element_text(face = "bold"),
      axis.text = element_text(color = "black"),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 15),
      legend.position = "none"
    )

  ggsave(file.path(output_dir, "manhattan.png"), p, width = plot_width, height = plot_height, dpi = plot_dpi)
  ggsave(file.path(output_dir, "manhattan.pdf"), p, width = plot_width, height = plot_height)

  fwrite(dt, file.path(output_dir, "manhattan_data.csv"))
  fwrite(q, file.path(output_dir, "manhattan_qtn_labels.csv"))

  p
}

load_smrf_tp <- function(index, qtn_dt) {
  out <- list()

  for (i in seq_len(nrow(index))) {
    fi <- tryCatch(load_smrf_fi(index$fi_file[i]), error = function(e) NULL)

    if (is.null(fi) || nrow(fi) == 0) next

    hits <- fi[
      FI > 0,
      .(SNP, Chromosome, Position)
    ]

    exact <- detect_exact_qtns(hits, qtn_dt)
    window <- detect_window_qtns(hits, qtn_dt, window_bp)

    out[[as.character(index$replicate[i])]] <- data.table(
      replicate = index$replicate[i],
      n_tp_exact = sum(exact$detected, na.rm = TRUE),
      n_tp_window = sum(window$detected, na.rm = TRUE),
      rep_tp_exact = any(exact$detected),
      rep_tp_window = any(window$detected)
    )
  }

  result <- rbindlist(out, fill = TRUE)

  if (nrow(result) > 0) {
    setorder(result, replicate)
    result <- unique(result, by = "replicate")
  }

  result
}

load_lmm_tp <- function(index, qtn_dt) {
  out <- list()

  for (i in seq_len(nrow(index))) {
    dt <- tryCatch(load_gemma_assoc(index$assoc_file[i]), error = function(e) NULL)

    if (is.null(dt) || nrow(dt) == 0) next

    threshold <- alpha / nrow(dt)

    hits <- dt[
      P <= threshold,
      .(SNP, Chromosome, Position)
    ]

    exact <- detect_exact_qtns(hits, qtn_dt)
    window <- detect_window_qtns(hits, qtn_dt, window_bp)

    out[[as.character(index$replicate[i])]] <- data.table(
      replicate = index$replicate[i],
      n_tp_exact = sum(exact$detected, na.rm = TRUE),
      n_tp_window = sum(window$detected, na.rm = TRUE),
      rep_tp_exact = any(exact$detected),
      rep_tp_window = any(window$detected)
    )
  }

  result <- rbindlist(out, fill = TRUE)

  if (nrow(result) > 0) {
    setorder(result, replicate)
    result <- unique(result, by = "replicate")
  }

  result
}

make_tp_plot_one_ld <- function(smrf_tp, lmm_tp, ld_text, output_dir) {
  n_qtn <- nrow(qtn_dt)

  panelA <- data.table(
    Method = names(tp_colors),
    successes = c(
      sum(lmm_tp$rep_tp_window, na.rm = TRUE),
      sum(lmm_tp$rep_tp_exact, na.rm = TRUE),
      sum(smrf_tp$rep_tp_window, na.rm = TRUE),
      sum(smrf_tp$rep_tp_exact, na.rm = TRUE)
    ),
    total = c(
      nrow(lmm_tp),
      nrow(lmm_tp),
      nrow(smrf_tp),
      nrow(smrf_tp)
    )
  )

  panelA[, detection_rate := successes / total]
  panelA[, `:=`(lower = detection_rate, upper = detection_rate)]

  for (i in seq_len(nrow(panelA))) {
    ci <- get_binom_ci(panelA$successes[i], panelA$total[i])
    panelA$lower[i] <- ci[1]
    panelA$upper[i] <- ci[2]
  }

  panelB <- data.table(
    Method = names(tp_colors),
    successes = c(
      sum(lmm_tp$n_tp_window, na.rm = TRUE),
      sum(lmm_tp$n_tp_exact, na.rm = TRUE),
      sum(smrf_tp$n_tp_window, na.rm = TRUE),
      sum(smrf_tp$n_tp_exact, na.rm = TRUE)
    ),
    total = c(
      nrow(lmm_tp) * n_qtn,
      nrow(lmm_tp) * n_qtn,
      nrow(smrf_tp) * n_qtn,
      nrow(smrf_tp) * n_qtn
    )
  )

  panelB[, detection_rate := successes / total]
  panelB[, `:=`(lower = detection_rate, upper = detection_rate)]

  for (i in seq_len(nrow(panelB))) {
    ci <- get_binom_ci(panelB$successes[i], panelB$total[i])
    panelB$lower[i] <- ci[1]
    panelB$upper[i] <- ci[2]
  }

  method_levels <- names(tp_colors)

  panelA[, Method := factor(Method, levels = method_levels)]
  panelB[, Method := factor(Method, levels = method_levels)]

  panelA[, label_y := pmin(pmax(upper + 0.025, detection_rate + 0.045), 0.985)]
  panelB[, label_y := pmin(pmax(upper + 0.025, detection_rate + 0.045), 0.985)]

  build_panel <- function(dt, title, ylabel) {
    ggplot(
      dt,
      aes(x = Method, y = detection_rate, fill = Method)
    ) +
      geom_col(width = 0.70, color = "black", linewidth = 0.25) +
      geom_errorbar(
        aes(ymin = lower, ymax = upper),
        width = 0.16,
        linewidth = 0.45
      ) +
      geom_text(
        aes(y = label_y, label = sprintf("%.2f", detection_rate)),
        fontface = "bold",
        size = 3.2
      ) +
      scale_fill_manual(values = tp_colors, guide = "none") +
      scale_y_continuous(
        limits = c(0, 1.03),
        breaks = seq(0, 1, by = 0.2),
        expand = expansion(mult = c(0, 0))
      ) +
      labs(title = title, x = NULL, y = ylabel) +
      theme_classic(base_size = 12) +
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        axis.text.x = element_text(face = "bold", size = 9),
        axis.text.y = element_text(color = "black"),
        axis.line = element_line(color = "black", linewidth = 0.5),
        panel.grid.major.y = element_line(color = "grey90", linewidth = 0.3),
        panel.grid.major.x = element_blank(),
        panel.grid.minor = element_blank()
      )
  }

  pA <- build_panel(
    panelA,
    "Replicates with at least one true positive",
    "Replicate-level detection rate"
  )

  pB <- build_panel(
    panelB,
    "Mean QTN-level detection rate",
    "QTN-level detection rate"
  )

  final <- (
    pA +
      pB +
      plot_layout(widths = c(1, 1))
  ) +
    plot_annotation(
      title = "True-positive detection performance",
      subtitle = paste0(
        "Ames weak additive; LD window ",
        ld_text,
        "; window-based detection used ±1 Mb around each simulated QTN"
      ),
      tag_levels = "A",
      theme = theme(
        plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
        plot.subtitle = element_text(hjust = 0.5, color = "grey30"),
        plot.tag = element_text(face = "bold", size = 15)
      )
    )

  ggsave(file.path(output_dir, "true_positive_detection.png"), final, width = 14.5, height = 6.2, dpi = plot_dpi)
  ggsave(file.path(output_dir, "true_positive_detection.pdf"), final, width = 14.5, height = 6.2)

  fwrite(panelA, file.path(output_dir, "true_positive_panelA.csv"))
  fwrite(panelB, file.path(output_dir, "true_positive_panelB.csv"))

  list(plot = final, panelA = panelA, panelB = panelB)
}

select_representative_rep <- function(smrf_index, gemma_index) {
  common_reps <- intersect(smrf_index$replicate, gemma_index$replicate)

  if (length(common_reps) == 0) {
    stop("No common SMRF/GEMMA replicates.")
  }

  ranking_list <- list()

  for (rep_i in common_reps) {
    fi_file <- smrf_index[replicate == rep_i, fi_file][1]

    dt <- tryCatch(load_smrf_fi(fi_file), error = function(e) NULL)

    if (is.null(dt) || nrow(dt) == 0) next

    ranking_list[[as.character(rep_i)]] <- data.table(
      replicate = rep_i,
      global_max_FI = max(dt$FI, na.rm = TRUE),
      global_sum_FI = sum(dt$FI, na.rm = TRUE),
      n_nonzero = sum(dt$FI > 0, na.rm = TRUE)
    )
  }

  ranking <- rbindlist(ranking_list, fill = TRUE)

  if (nrow(ranking) == 0) {
    stop("Could not rank representative replicates.")
  }

  setorder(ranking, -global_max_FI, -global_sum_FI, -n_nonzero, replicate)

  list(
    selected_replicate = ranking$replicate[1],
    ranking = ranking
  )
}

## ============================================================
## PROCESS EACH LD THRESHOLD
## ============================================================

status <- data.table()
tp_all <- list()

for (i in seq_len(nrow(ld_levels))) {
  ld_label_i <- ld_levels$ld_label[i]
  ld_text_i <- ld_levels$ld_text[i]
  ld_numeric_i <- ld_levels$ld_numeric[i]

  cat("\n\n============================================================\n")
  cat("PROCESSING AMES WEAK ADDITIVE LD WINDOW: ", ld_text_i, "\n", sep = "")
  cat("============================================================\n")

  out_dir_i <- file.path(out_root, paste0("weak_additive_ld_r2_", ld_label_i))
  dir.create(out_dir_i, recursive = TRUE, showWarnings = FALSE)

  smrf_index <- find_smrf_files_for_ld(ld_label_i)
  gemma_index <- find_gemma_files_for_ld(ld_label_i)

  cat("SMRF FI files:", nrow(smrf_index), "\n")
  cat("GEMMA assoc files:", nrow(gemma_index), "\n")

  fwrite(smrf_index, file.path(out_dir_i, "smrf_file_index.csv"))
  fwrite(gemma_index, file.path(out_dir_i, "gemma_file_index.csv"))

  if (nrow(smrf_index) == 0 || nrow(gemma_index) == 0) {
    status <- rbind(
      status,
      data.table(
        ld_label = ld_label_i,
        ld_text = ld_text_i,
        smrf_reps = nrow(smrf_index),
        gemma_reps = nrow(gemma_index),
        representative_rep = NA_integer_,
        status = "missing_files",
        output_dir = out_dir_i
      ),
      fill = TRUE
    )
    next
  }

  common_reps <- intersect(smrf_index$replicate, gemma_index$replicate)

  smrf_index <- smrf_index[replicate %in% common_reps]
  gemma_index <- gemma_index[replicate %in% common_reps]

  rep_result <- select_representative_rep(smrf_index, gemma_index)

  selected_rep <- rep_result$selected_replicate

  cat("Common reps:", length(common_reps), "\n")
  cat("Representative replicate:", selected_rep, "\n")

  fwrite(rep_result$ranking, file.path(out_dir_i, "representative_replicate_ranking.csv"))

  fi_file <- smrf_index[replicate == selected_rep, fi_file][1]
  assoc_file <- gemma_index[replicate == selected_rep, assoc_file][1]

  fi_dt <- load_smrf_fi(fi_file)
  assoc_dt <- load_gemma_assoc(assoc_file)

  wifi_data <- build_wifi_data(fi_dt, assoc_dt)

  make_wifi_plot(
    wifi_dt = wifi_data$data,
    chr_metadata = wifi_data$chr_metadata,
    qtn_dt = qtn_dt,
    label = ld_text_i,
    output_dir = out_dir_i
  )

  make_manhattan_plot(
    assoc_dt = assoc_dt,
    qtn_dt = qtn_dt,
    label = ld_text_i,
    output_dir = out_dir_i
  )

  smrf_tp <- load_smrf_tp(smrf_index, qtn_dt)
  lmm_tp <- load_lmm_tp(gemma_index, qtn_dt)

  fwrite(smrf_tp, file.path(out_dir_i, "smrf_tp_by_replicate.csv"))
  fwrite(lmm_tp, file.path(out_dir_i, "lmm_tp_by_replicate.csv"))

  tp_result <- make_tp_plot_one_ld(
    smrf_tp = smrf_tp,
    lmm_tp = lmm_tp,
    ld_text = ld_text_i,
    output_dir = out_dir_i
  )

  panelA <- copy(tp_result$panelA)
  panelB <- copy(tp_result$panelB)

  panelA[, `:=`(
    ld_label = ld_label_i,
    ld_text = ld_text_i,
    ld_numeric = ld_numeric_i,
    panel = "replicate_level"
  )]

  panelB[, `:=`(
    ld_label = ld_label_i,
    ld_text = ld_text_i,
    ld_numeric = ld_numeric_i,
    panel = "qtn_level"
  )]

  tp_all[[ld_label_i]] <- rbind(panelA, panelB, fill = TRUE)

  status <- rbind(
    status,
    data.table(
      ld_label = ld_label_i,
      ld_text = ld_text_i,
      smrf_reps = nrow(smrf_index),
      gemma_reps = nrow(gemma_index),
      common_reps = length(common_reps),
      representative_rep = selected_rep,
      status = "success",
      output_dir = out_dir_i
    ),
    fill = TRUE
  )
}

## ============================================================
## COMBINED LD PERFORMANCE PLOT
## ============================================================

tp_combined <- rbindlist(tp_all, fill = TRUE)

if (nrow(tp_combined) > 0) {
  fwrite(tp_combined, file.path(out_root, "combined_tp_detection_by_ld_threshold.csv"))

  tp_plot_dt <- tp_combined[
    panel == "qtn_level",
    .(
      ld_numeric,
      ld_text,
      Method,
      detection_rate,
      lower,
      upper
    )
  ]

  tp_plot_dt[, Method := factor(Method, levels = names(tp_colors))]
  tp_plot_dt[, ld_text := factor(ld_text, levels = ld_levels$ld_text)]

  p_combined <- ggplot(
    tp_plot_dt,
    aes(
      x = ld_text,
      y = detection_rate,
      color = Method,
      group = Method
    )
  ) +
    geom_line(linewidth = 0.75) +
    geom_point(size = 2.4) +
    geom_errorbar(
      aes(ymin = lower, ymax = upper),
      width = 0.08,
      linewidth = 0.4,
      alpha = 0.75
    ) +
    scale_color_manual(values = tp_colors) +
    scale_y_continuous(
      limits = c(0, 1.03),
      breaks = seq(0, 1, by = 0.2),
      expand = expansion(mult = c(0, 0))
    ) +
    labs(
      title = "QTN-level detection across LD-window thresholds",
      subtitle = "Ames weak additive scenario",
      x = "LD threshold used to define marker set",
      y = "QTN-level detection rate",
      color = NULL
    ) +
    theme_classic(base_size = 12) +
    theme(
      axis.line = element_line(color = "black", linewidth = 0.55),
      axis.title = element_text(face = "bold"),
      axis.text = element_text(color = "black"),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 15),
      plot.subtitle = element_text(hjust = 0.5, color = "grey30"),
      legend.position = "bottom",
      legend.text = element_text(size = 8.8)
    )

  ggsave(
    file.path(out_root, "combined_qtn_level_detection_by_ld_threshold.png"),
    p_combined,
    width = 10.5,
    height = 6.0,
    dpi = plot_dpi
  )

  ggsave(
    file.path(out_root, "combined_qtn_level_detection_by_ld_threshold.pdf"),
    p_combined,
    width = 10.5,
    height = 6.0
  )
}

fwrite(status, file.path(out_root, "ames_weak_additive_ld_plot_status.csv"))
fwrite(qtn_dt, file.path(out_root, "ames_weak_additive_qtn_table.csv"))

cat("\n\n============================================================\n")
cat("AMES WEAK ADDITIVE LD PLOTS FINISHED\n")
cat("============================================================\n")

cat("\nStatus:\n")
print(status)

cat("\nOutput root:\n")
cat(out_root, "\n")
