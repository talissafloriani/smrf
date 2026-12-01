#!/usr/bin/env Rscript
# Rebuilds the composite Figures 6 and 7 as vector graphics.
#
# Each row is one scenario, with four panels:
#   A  SMRF feature importance along the genome for one replicate
#   B  null distribution of the SMRF global test statistic for that replicate
#   C  LMM (GEMMA) -log10(p) for the same replicate
#   D  detection rates over all replicates, with exact 95% intervals
#
# Usage:
#   Rscript revision/R/plot_composite_figures.R <smrf_root> <gemma_dir> <settings_dir> \
#       <summary_csv> <out_dir> [replicate]
#
#   summary_csv  maize_detection_summary.csv from run_detection_summary.R
#   replicate    replicate shown in panels A to C (default 1, chosen before looking at results)
#
# Writes figure_6.pdf / figure_7.pdf (vector, fonts embedded as text) and 600 dpi PNG copies.

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 5)
smrf_root <- args[1]; gemma_dir <- args[2]; settings_dir <- args[3]
summary_csv <- args[4]; out_dir <- args[5]
show_rep <- if (length(args) >= 6) as.integer(args[6]) else 1L
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "detection_metrics.R"))
cfg <- fread(file.path(here, "..", "config", "maize_scenarios.csv"), na.strings = "")
summ <- fread(summary_csv)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

figures <- list(
  figure_6 = c(weak_additive = "Weak additive", extreme_rare_additive = "Weak additive\n(rare QTNs)"),
  figure_7 = c(weak_dominance = "Weak dominance", epistasis = "Epistasis", combined = "Combined")
)

## ------------------------------------------------------------ style
base_size <- 8
theme_fig <- theme_classic(base_size = base_size) +
  theme(plot.title = element_text(face = "bold", size = base_size + 1, hjust = 0),
        axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3),
        legend.position = "none", strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = base_size),
        plot.margin = margin(4, 6, 4, 4))
chr_cols <- c("#1F3A5F", "#7FA7C9")      # alternating chromosomes
qtn_col <- "#C23B22"                     # simulated QTN positions
method_cols <- c("LMM" = "#8C8C8C", "SMRF" = "#2B6CB0")

## ------------------------------------------------------------ genome axis
# Chromosome lengths are taken from the largest marker position seen in the inputs.
genome_axis <- function(pos_tables) {
  all_pos <- rbindlist(lapply(pos_tables, function(d) d[, .(chr, pos)]))
  lens <- all_pos[, .(len = max(pos)), by = chr][order(chr)]
  lens[, offset := cumsum(c(0, head(as.numeric(len), -1)))]
  lens[, mid := offset + len / 2]
  lens
}
add_cum <- function(d, ax) { d <- merge(d, ax[, .(chr, offset)], by = "chr"); d[, cum := pos + offset]; d }

manhattan <- function(d, yvar, ax, qtns, ylab, hline = NULL, hline_lab = NULL) {
  d <- add_cum(copy(d), ax)
  d[, col := factor(chr %% 2)]
  p <- ggplot(d, aes(cum, .data[[yvar]])) +
    geom_vline(data = add_cum(copy(qtns), ax), aes(xintercept = cum),
               colour = qtn_col, linetype = "22", linewidth = 0.35) +
    geom_point(aes(colour = col), size = 0.5, shape = 16) +
    scale_colour_manual(values = chr_cols) +
    scale_x_continuous("Chromosome", breaks = ax$mid, labels = ax$chr, expand = expansion(mult = 0.01)) +
    scale_y_continuous(ylab, expand = expansion(mult = c(0.02, 0.08))) +
    theme_fig
  if (!is.null(hline)) {
    p <- p + expand_limits(y = hline * 1.1) + geom_hline(yintercept = hline, linetype = "dashed", linewidth = 0.3) +
      annotate("text", x = 0, y = hline, label = hline_lab,
               hjust = 0, vjust = -0.4, size = base_size / .pt * 0.85)
  }
  p
}

## ------------------------------------------------------------ panels
panel_D_metrics <- data.table(
  method = c("LMM", "LMM", "SMRF", "SMRF", "SMRF"),
  label  = c("LMM, within 1 Mb", "LMM, exact QTN", "SMRF, within 1 Mb", "SMRF, exact QTN", "SMRF, null-calibrated"),
  rep_metric = c("significant SNP within 1 Mb of any QTN", "any QTN significant",
                 "significant and FI > 0 within 1 Mb of any QTN", "significant and any QTN with FI > 0",
                 "significant and window FI above null 95th percentile"),
  qtn_metric = c("per-QTN: significant SNP within 1 Mb", "per-QTN: QTN significant",
                 "per-QTN: significant and FI > 0 within 1 Mb", "per-QTN: significant and FI > 0",
                 "per-QTN: significant and window FI above null 95th percentile")
)

detection_panel <- function(s) {
  d <- rbind(
    merge(panel_D_metrics[, .(method, label, metric = rep_metric)], summ[scenario == s],
          by = c("method", "metric"))[, level := "Replicates"],
    merge(panel_D_metrics[, .(method, label, metric = qtn_metric)], summ[scenario == s],
          by = c("method", "metric"))[, level := "Per QTN"]
  )
  d[, label := factor(label, levels = panel_D_metrics$label)]
  d[, level := factor(level, levels = c("Replicates", "Per QTN"))]
  d[, label := factor(label, levels = rev(panel_D_metrics$label))]
  ggplot(d, aes(label, rate, fill = method)) +
    geom_col(width = 0.7) +
    geom_errorbar(aes(ymin = ci_lower, ymax = ci_upper), width = 0.25, linewidth = 0.3) +
    geom_text(aes(y = ci_upper, label = sprintf("%.2f", rate)), hjust = -0.2, size = base_size / .pt * 0.8) +
    coord_flip(clip = "off") +
    facet_wrap(~level, nrow = 1) +
    scale_fill_manual(values = method_cols) +
    scale_y_continuous("Detection rate", limits = c(0, 1.25), breaks = seq(0, 1, 0.5),
                       expand = expansion(mult = c(0, 0))) +
    labs(x = NULL) + theme_fig
}

perm_panel <- function(rep_dir) {
  nd <- fread(file.path(rep_dir, "perm_distribution.csv"))
  ps <- fread(file.path(rep_dir, "perm_summary.csv"))
  lab <- sprintf("Observed T = %.2e\nEmpirical p = %.3f", ps$T_obs[1], ps$p_emp[1])
  rng <- range(c(nd$T_perm, ps$T_obs[1]))
  ggplot(nd, aes(T_perm)) +
    geom_histogram(bins = 30, fill = "#9DB9D5", colour = "white", linewidth = 0.2) +
    geom_vline(xintercept = ps$T_obs[1], colour = qtn_col, linewidth = 0.5) +
    annotate("label", x = rng[1], y = Inf, label = lab, hjust = 0, vjust = 1.1,
             size = base_size / .pt * 0.85, label.size = 0.2, label.padding = unit(0.12, "lines")) +
    scale_x_continuous("Permuted test statistic", labels = function(x) formatC(x, format = "e", digits = 0),
                       guide = guide_axis(check.overlap = TRUE),
                       n.breaks = 3) +
    scale_y_continuous("Permutations", expand = expansion(mult = c(0, 0.25))) +
    theme_fig
}

## ------------------------------------------------------------ build
for (fig in names(figures)) {
  scen <- figures[[fig]]
  rows <- list()
  for (s in names(scen)) {
    message(fig, ": ", s)
    i <- which(cfg$scenario == s)
    qtns <- read_qtns(cfg$qtn_files[i], settings_dir, cfg$qtn_trait[i])
    rep_dir <- file.path(smrf_root, cfg$smrf_dir[i], sprintf("rep_%03d", show_rep))
    fi <- fread(file.path(rep_dir, "feature_importance_nonzero.csv"), select = c("SNP", "Importance"))
    fi <- cbind(fi, parse_snp(fi$SNP))[!is.na(chr)]

    hits <- fread(file.path(gemma_dir, paste0(cfg$gemma_prefix[i], "__hits_p1e-3.tsv")))
    nsnp <- fread(file.path(gemma_dir, paste0(cfg$gemma_prefix[i], "__n_snps.tsv")))
    hits <- hits[!grepl("_manual|_test", file)][rep_from_name(file) == show_rep]
    n_tested <- nsnp[!grepl("_manual|_test", file)][rep_from_name(file) == show_rep, n_snps_tested][1]
    lmm <- hits[, .(chr = as.integer(chr), pos = as.numeric(ps), logp = -log10(p_wald))]

    ax <- genome_axis(list(fi, lmm, qtns))
    pA <- manhattan(fi, "Importance", ax, qtns, "Feature importance")
    pB <- perm_panel(rep_dir)
    pC <- manhattan(lmm, "logp", ax, qtns, expression(-log[10](italic(p))),
                    hline = -log10(0.05 / n_tested), hline_lab = "Bonferroni") +
      coord_cartesian(ylim = c(3, NA))
    pD <- detection_panel(s)

    tag <- ggplot() + annotate("text", x = 0, y = 0, label = scen[[s]], angle = 90, fontface = "bold",
                               size = (base_size + 1) / .pt, lineheight = 0.9) +
      coord_cartesian(xlim = c(-1, 1), clip = "off") + theme_void()
    rows[[s]] <- tag + pA + pB + pC + pD + plot_layout(widths = c(0.2, 1.3, 0.8, 1.3, 1.3))
  }
  top <- wrap_plots(lapply(c("A  SMRF feature importance", "B  SMRF global test",
                             "C  LMM (GEMMA)", "D  Detection over replicates"),
                           function(t) ggplot() + labs(title = t) + theme_void(base_size) +
                             theme(plot.title = element_text(face = "bold", size = base_size + 1))),
                    nrow = 1)
  top <- plot_spacer() + top + plot_layout(widths = c(0.2, 4.7))
  p <- wrap_plots(c(list(top), rows), ncol = 1, heights = c(0.08, rep(1, length(rows))))
  w <- 180 / 25.4; h <- (0.25 + 1.9 * length(rows))
  ggsave(file.path(out_dir, paste0(fig, ".pdf")), p, width = w * 1.45, height = h, device = cairo_pdf)
  ggsave(file.path(out_dir, paste0(fig, ".png")), p, width = w * 1.45, height = h, dpi = 600, bg = "white")
}
message("Done: ", out_dir)
