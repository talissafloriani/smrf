#!/usr/bin/env Rscript
# Figures 6 and 7 (Reviewer 2, point 8): vector PDFs for the manuscript.
#
# Layout and colours of the first rebuild (plot_composite_figures.R); panel D uses the layout of the
# Supplementary "Detection Performance" panels (two subpanels, six vertical bars) in the same colours.
#
# Output, for each figure:
#   <out_dir>/figure_6/<scenario>_A_feature_importance.pdf   SMRF feature importance along the genome
#   <out_dir>/figure_6/<scenario>_B_global_test.pdf          null distribution of the SMRF global test
#   <out_dir>/figure_6/<scenario>_C_lmm.pdf                  LMM (GEMMA) -log10(p)
#   <out_dir>/figure_6/<scenario>_D_detection.pdf            detection rates over replicates
#   <out_dir>/figure_6.pdf                                   all panels together (rows = scenarios)
#   <out_dir>/figure_6.png                                   600 dpi copy, for slides
#   (same for figure_7) and <out_dir>/panel_D_rates.csv with the numbers behind every bar.
#
# Usage, from the repository root:
#   Rscript revision/R/plot_figures_6_7.R <smrf_root> <gemma_dir> <settings_dir> <per_rep_csv> <out_dir> [replicate]
#
#   smrf_root    folder with maize/<scenario>/rep_XXX/: feature_importance.csv (all SNPs; preferred) or
#                feature_importance_nonzero.csv, plus perm_distribution.csv and perm_summary.csv
#   gemma_dir    <prefix>__hits_p1e-3.tsv and <prefix>__n_snps.tsv for each scenario
#   settings_dir manuscript_pipeline/simulation_settings (the *_Selected_QTNs.txt files)
#   per_rep_csv  maize_detection_per_rep.csv (scenario x method x replicate: n_exact, n_window, n_qtn, global_sig)
#   replicate    replicate shown in panels A-C (default 1, fixed before looking at results)

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 5)
smrf_root <- args[1]; gemma_dir <- args[2]; settings_dir <- args[3]
per_rep_csv <- args[4]; out_dir <- args[5]
show_rep <- if (length(args) >= 6) as.integer(args[6]) else 1L

here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "detection_metrics.R"))       # cp_ci(), parse_snp(), rep_from_name(), read_qtns()
cfg <- fread(file.path(here, "..", "config", "maize_scenarios.csv"), na.strings = "")
per_rep <- fread(per_rep_csv)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

figures <- list(
  figure_6 = c(weak_additive = "Weak additive", extreme_rare_additive = "Weak additive\n(rare QTNs)"),
  figure_7 = c(weak_dominance = "Weak dominance", epistasis = "Epistasis", combined = "Combined")
)

## ============================================================ style
base_size <- 8
theme_fig <- theme_classic(base_size = base_size) +
  theme(plot.title = element_text(face = "bold", size = base_size + 1, hjust = 0),
        axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3),
        axis.text = element_text(colour = "black"),
        legend.position = "none", plot.margin = margin(4, 6, 4, 4))
chr_cols <- c("#1F3A5F", "#7FA7C9")      # alternating chromosomes
qtn_col  <- "#C23B22"                    # simulated QTN positions, observed statistic
hist_col <- "#9DB9D5"

# Panel D: same bars and labels as the Supplementary panels.
# "Loc." = FI > 0, no test; "Sig." = significant global test (SMRF) or Bonferroni (LMM).
tp_colors <- c(
  "LMM\nWindow\nSig."  = "#6E6E6E",
  "LMM\nExact\nSig."   = "#B3B3B3",
  "SMRF\nWindow\nLoc." = "#1F3A5F",
  "SMRF\nExact\nLoc."  = "#2B6CB0",
  "SMRF\nWindow\nSig." = "#7FA7C9",
  "SMRF\nExact\nSig."  = "#C3D6EA"
)

## ============================================================ genome axis
genome_axis <- function(pos_tables) {
  all_pos <- rbindlist(lapply(pos_tables, function(d) d[, .(chr, pos)]))
  lens <- all_pos[, .(len = max(pos)), by = chr][order(chr)]
  lens[, offset := cumsum(c(0, head(as.numeric(len), -1)))]
  lens[, mid := offset + len / 2]
  lens
}
add_cum <- function(d, ax) { d <- merge(d, ax[, .(chr, offset)], by = "chr"); d[, cum := pos + offset]; d }

genome_plot <- function(d, yvar, ax, qtns) {
  d <- add_cum(copy(d), ax)
  d[, col := factor(chr %% 2)]
  ggplot(d, aes(cum, .data[[yvar]])) +
    geom_vline(data = add_cum(copy(qtns), ax), aes(xintercept = cum),
               colour = qtn_col, linetype = "22", linewidth = 0.35) +
    geom_point(aes(colour = col), size = 0.5, shape = 16) +
    scale_colour_manual(values = chr_cols) +
    scale_x_continuous("Chromosome", breaks = ax$mid, labels = ax$chr, expand = expansion(mult = 0.01)) +
    theme_fig
}

## ============================================================ panels
# A: feature importance on a 0-1 scale (as in the manuscript), so SNPs with FI = 0 or 1/50 sit on the axis.
panel_A <- function(fi, ax, qtns) {
  genome_plot(fi, "Importance", ax, qtns) +
    scale_y_continuous("Feature importance", limits = c(0, 1), breaks = seq(0, 1, 0.25),
                       expand = expansion(mult = c(0, 0.02))) +
    coord_cartesian(clip = "off")
}

# B: null distribution of the global test statistic for the replicate shown
panel_B <- function(rep_dir) {
  nd <- fread(file.path(rep_dir, "perm_distribution.csv"))
  ps <- fread(file.path(rep_dir, "perm_summary.csv"))
  lab <- sprintf("Observed T = %.2e\nEmpirical p = %.3f", ps$T_obs[1], ps$p_emp[1])
  rng <- range(c(nd$T_perm, ps$T_obs[1]))
  ggplot(nd, aes(T_perm)) +
    geom_histogram(bins = 30, fill = hist_col, colour = "white", linewidth = 0.2) +
    geom_vline(xintercept = ps$T_obs[1], colour = qtn_col, linewidth = 0.5) +
    annotate("label", x = rng[1], y = Inf, label = lab, hjust = 0, vjust = 1.1,
             size = base_size / .pt * 0.85, label.size = 0.2, label.padding = unit(0.12, "lines")) +
    scale_x_continuous("Permuted test statistic", labels = function(x) formatC(x, format = "e", digits = 0),
                       guide = guide_axis(check.overlap = TRUE), n.breaks = 3) +
    scale_y_continuous("Permutations", expand = expansion(mult = c(0, 0.25))) +
    theme_fig
}

# C: LMM -log10(p); only SNPs with p < 1e-3 are kept in the GEMMA export, so the axis starts at 3
panel_C <- function(lmm, ax, qtns, bonf) {
  genome_plot(lmm, "logp", ax, qtns) +
    scale_y_continuous(expression(-log[10](italic(p))), expand = expansion(mult = c(0.02, 0.08))) +
    expand_limits(y = bonf * 1.1) +
    geom_hline(yintercept = bonf, linetype = "dashed", linewidth = 0.3) +
    annotate("text", x = 0, y = bonf, label = "Bonferroni", hjust = 0, vjust = -0.4,
             size = base_size / .pt * 0.85) +
    coord_cartesian(ylim = c(3, NA))
}

# D: rates over replicates, from maize_detection_per_rep.csv
detection_rates <- function(s) {
  l <- per_rep[scenario == s & method == "LMM"]
  m <- per_rep[scenario == s & method == "SMRF"]
  sig <- m$global_sig %in% TRUE
  rows <- list(
    list("LMM\nWindow\nSig.",  l$n_window > 0,       l$n_window,       l$n_qtn),
    list("LMM\nExact\nSig.",   l$n_exact > 0,        l$n_exact,        l$n_qtn),
    list("SMRF\nWindow\nLoc.", m$n_window > 0,       m$n_window,       m$n_qtn),
    list("SMRF\nExact\nLoc.",  m$n_exact > 0,        m$n_exact,        m$n_qtn),
    list("SMRF\nWindow\nSig.", sig & m$n_window > 0, m$n_window * sig, m$n_qtn),
    list("SMRF\nExact\nSig.",  sig & m$n_exact > 0,  m$n_exact * sig,  m$n_qtn)
  )
  out <- rbindlist(lapply(rows, function(r) rbind(
    data.table(level = "replicate", Method = r[[1]], successes = sum(r[[2]]), total = length(r[[2]])),
    data.table(level = "qtn",       Method = r[[1]], successes = sum(r[[3]]), total = sum(r[[4]])))))
  out[, rate := successes / total]
  ci <- cp_ci(out$successes, out$total)
  out[, `:=`(lower = ci$lower, upper = ci$upper)]
  out[, label_y := pmin(upper + 0.06, 1.08)]
  out[, Method := factor(Method, levels = names(tp_colors))]
  out[, scenario := s]
  out
}

tp_panel <- function(dt, title, ylabel, tag) {
  ggplot(dt, aes(Method, rate, fill = Method)) +
    geom_col(width = 0.7, colour = "black", linewidth = 0.2) +
    geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.18, linewidth = 0.3) +
    geom_text(aes(y = label_y, label = sprintf("%.2f", rate)), fontface = "bold",
              size = base_size / .pt * 0.8) +
    scale_fill_manual(values = tp_colors) +
    scale_y_continuous(ylabel, limits = c(0, 1.12), breaks = seq(0, 1, 0.2),
                       expand = expansion(mult = c(0, 0))) +
    labs(title = title, x = NULL, tag = tag) +
    theme_fig +
    theme(plot.title = element_text(hjust = 0.5, size = base_size),
          plot.tag = element_text(face = "bold", size = base_size),
          axis.text.x = element_text(face = "bold", size = base_size - 2.5, lineheight = 0.85),
          panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.25))
}
panel_D <- function(rates) {
  tp_panel(rates[level == "replicate"], "Replicates with at least\none true positive",
           "Replicate-level detection rate", "A") +
    tp_panel(rates[level == "qtn"], "Mean QTN-level\ndetection rate", "QTN-level detection rate", "B")
}

## ============================================================ build
headers <- c("A  SMRF feature importance", "B  SMRF global test", "C  LMM (GEMMA)", "D  Detection over replicates")
col_w <- c(0.2, 1.3, 0.8, 1.3, 2.6)
all_rates <- list()
for (fig in names(figures)) {
  scen <- figures[[fig]]
  fig_dir <- file.path(out_dir, fig); dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
  rows <- list()
  for (s in names(scen)) {
    message(fig, ": ", s)
    i <- which(cfg$scenario == s)
    qtns <- read_qtns(cfg$qtn_files[i], settings_dir, cfg$qtn_trait[i])
    rep_dir <- file.path(smrf_root, cfg$smrf_dir[i], sprintf("rep_%03d", show_rep))
    fi_file <- file.path(rep_dir, "feature_importance.csv")
    if (!file.exists(fi_file)) fi_file <- file.path(rep_dir, "feature_importance_nonzero.csv")
    fi <- fread(fi_file, select = c("SNP", "Importance"))
    fi <- cbind(fi, parse_snp(fi$SNP))[!is.na(chr)]

    hits <- fread(file.path(gemma_dir, paste0(cfg$gemma_prefix[i], "__hits_p1e-3.tsv")))
    nsnp <- fread(file.path(gemma_dir, paste0(cfg$gemma_prefix[i], "__n_snps.tsv")))
    hits <- hits[!grepl("_manual|_test", file)][rep_from_name(file) == show_rep]
    n_tested <- nsnp[!grepl("_manual|_test", file)][rep_from_name(file) == show_rep, n_snps_tested][1]
    lmm <- hits[, .(chr = as.integer(chr), pos = as.numeric(ps), logp = -log10(p_wald))]
    bonf <- -log10(0.05 / n_tested)

    ax <- genome_axis(list(fi, lmm, qtns))
    pA <- panel_A(fi, ax, qtns)
    pB <- panel_B(rep_dir)
    pC <- panel_C(lmm, ax, qtns, bonf)
    rates <- detection_rates(s); all_rates[[s]] <- rates
    pD <- panel_D(rates)

    ## each panel on its own (titles name the panel and scenario)
    ttl <- function(p, t) p + labs(title = paste0(t, ": ", gsub("\n", " ", scen[[s]])))
    ggsave(file.path(fig_dir, paste0(s, "_A_feature_importance.pdf")), ttl(pA, headers[1]),
           width = 5, height = 2.4, device = cairo_pdf)
    ggsave(file.path(fig_dir, paste0(s, "_B_global_test.pdf")), ttl(pB, headers[2]),
           width = 3.2, height = 2.4, device = cairo_pdf)
    ggsave(file.path(fig_dir, paste0(s, "_C_lmm.pdf")), ttl(pC, headers[3]),
           width = 5, height = 2.4, device = cairo_pdf)
    ggsave(file.path(fig_dir, paste0(s, "_D_detection.pdf")),
           pD + plot_annotation(title = paste0(headers[4], ": ", gsub("\n", " ", scen[[s]])),
                                theme = theme(plot.title = element_text(face = "bold", size = base_size + 1))),
           width = 6.5, height = 2.6, device = cairo_pdf)

    ## row of the composite
    tag <- ggplot() + annotate("text", x = 0, y = 0, label = scen[[s]], angle = 90, fontface = "bold",
                               size = (base_size + 1) / .pt, lineheight = 0.9) +
      coord_cartesian(xlim = c(-1, 1), clip = "off") + theme_void()
    rows[[s]] <- tag + pA + pB + pC + pD[[1]] + pD[[2]] +
      plot_layout(widths = c(col_w[1:4], col_w[5] / 2, col_w[5] / 2))
  }
  top <- wrap_plots(lapply(headers, function(t) ggplot() + labs(title = t) + theme_void(base_size) +
                             theme(plot.title = element_text(face = "bold", size = base_size + 1))),
                    nrow = 1, widths = col_w[2:5])
  top <- plot_spacer() + top + plot_layout(widths = c(col_w[1], sum(col_w[2:5])))
  p <- wrap_plots(c(list(top), rows), ncol = 1, heights = c(0.08, rep(1, length(rows))))
  w <- 12.5; h <- 0.25 + 2.2 * length(rows)
  ggsave(file.path(out_dir, paste0(fig, ".pdf")), p, width = w, height = h, device = cairo_pdf)
  ggsave(file.path(out_dir, paste0(fig, ".png")), p, width = w, height = h, dpi = 600, bg = "white")
}
fwrite(rbindlist(all_rates), file.path(out_dir, "panel_D_rates.csv"))
message("Done: ", out_dir)
