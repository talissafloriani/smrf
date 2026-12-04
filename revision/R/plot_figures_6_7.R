#!/usr/bin/env Rscript
# Figures 6 and 7 (Reviewer 2, point 8), in the style of the Supplementary Material figures.
#
# For every scenario it writes each panel as its own vector PDF, and then the
# composite figure with all scenarios together:
#
#   <out_dir>/figure_6/weak_additive_A_genome_wifi.pdf      SMRF feature importance (Genome-WiFi)
#   <out_dir>/figure_6/weak_additive_B_permutation.pdf      SMRF empirical null distribution
#   <out_dir>/figure_6/weak_additive_C_manhattan.pdf        LMM (GEMMA) Manhattan plot
#   <out_dir>/figure_6/weak_additive_D_detection.pdf        detection rates, same layout as the
#                                                           Supplementary "Detection Performance" panel
#   ... one set per scenario ...
#   <out_dir>/figure_6.pdf  and  figure_7.pdf               composites (rows = scenarios, columns = A-D)
#   <out_dir>/all_panels.pdf                                every single panel, one per page
#   PNG copies (600 dpi) of the composites.
#
# Usage, from the repository root:
#   Rscript revision/R/plot_figures_6_7.R <smrf_root> <gemma_dir> <settings_dir> \
#       <per_rep_csv> <out_dir> [replicate] [null_calibrated]
#
#   smrf_root     folder holding maize/<scenario>/rep_XXX/ (feature_importance_nonzero.csv,
#                 perm_distribution.csv, perm_summary.csv)
#   gemma_dir     folder with <prefix>__hits_p1e-3.tsv and <prefix>__n_snps.tsv for each scenario
#   settings_dir  manuscript_pipeline/simulation_settings (the *_Selected_QTNs.txt files)
#   per_rep_csv   maize_detection_per_rep.csv (one row per scenario x method x replicate)
#   replicate     replicate shown in panels A-C (default 1, fixed before looking at results)
#   null_calibrated  FALSE (default) keeps panel D identical to the Supplementary template (6 bars);
#                    TRUE adds a null-calibrated SMRF bar (Reviewer 2, point 1)

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 5)
smrf_root <- args[1]; gemma_dir <- args[2]; settings_dir <- args[3]
per_rep_csv <- args[4]; out_dir <- args[5]
show_rep <- if (length(args) >= 6) as.integer(args[6]) else 1L
add_null_cal <- if (length(args) >= 7) as.logical(args[7]) else FALSE

here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "detection_metrics.R"))       # cp_ci(), parse_snp(), rep_from_name(), read_qtns()
cfg <- fread(file.path(here, "..", "config", "maize_scenarios.csv"), na.strings = "")
per_rep <- fread(per_rep_csv)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

figures <- list(
  figure_6 = c(weak_additive = "Weak additive", extreme_rare_additive = "Weak additive\n(rare QTNs)"),
  figure_7 = c(weak_dominance = "Weak dominance", epistasis = "Epistasis", combined = "Combined")
)

## ============================================================ style (Supplementary Material)
chr_color_1 <- "#2F6BFF"; chr_color_2 <- "#F28E6B"
qtn_line_color <- "#22B8CF"; qtn_label_color <- "#0077B6"
significant_color <- "#D81B60"; bonferroni_color <- "#4A4A4A"
null_light <- "#9FD3E4"; null_dark <- "#56B9CC"; observed_color <- "#CC1E8A"

# Panel D bars, same labels and colours as the Supplementary detection panels.
# "Loc." = FI > 0 (no test); "Sig." = significant global test and FI > 0.
tp_colors <- c(
  "LMM\nWindow\nSig."  = "#E76F51",
  "LMM\nExact\nSig."   = "#F4A261",
  "SMRF\nWindow\nLoc." = "#3A86FF",
  "SMRF\nExact\nLoc."  = "#0077B6",
  "SMRF\nWindow\nSig." = "#8ECAE6",
  "SMRF\nExact\nSig."  = "#219EBC",
  "SMRF\nNull-cal.\nSig." = "#023047"
)
if (!add_null_cal) tp_colors <- tp_colors[names(tp_colors) != "SMRF\nNull-cal.\nSig."]

theme_supp <- function(base_size = 12) {
  theme_classic(base_size = base_size) +
    theme(
      axis.line = element_line(color = "black", linewidth = 0.55),
      axis.title = element_text(face = "bold"),
      axis.text = element_text(color = "black"),
      plot.title = element_text(hjust = 0.5, face = "bold", size = base_size + 3),
      plot.subtitle = element_text(hjust = 0.5, color = "grey30"),
      legend.position = "none"
    )
}

## ============================================================ genome axis
genome_axis <- function(pos_tables) {
  all_pos <- rbindlist(lapply(pos_tables, function(d) d[, .(chr, pos)]))
  lens <- all_pos[, .(len = max(pos)), by = chr][order(chr)]
  lens[, offset := cumsum(c(0, head(as.numeric(len), -1)))]
  lens[, mid := offset + len / 2]
  lens
}
add_cum <- function(d, ax) { d <- merge(d, ax[, .(chr, offset)], by = "chr"); d[, pos_cum := pos + offset]; d }

qtn_labels <- function(qtns, ax, y_top) {
  q <- add_cum(copy(qtns), ax)[order(pos_cum)]
  q[, qtn_label := paste0("QTN ", .I)]
  q[, label_y := y_top * c(0.97, 0.89, 0.81, 0.73)[(seq_len(.N) - 1) %% 4 + 1]]
  q
}

## ============================================================ panels
panel_A <- function(fi, qtns, ax, subtitle, k = 1, labels = TRUE) {
  d <- add_cum(copy(fi), ax)
  d[, chr_f := factor(chr %% 2)]
  y_top <- max(d$Importance) * 1.12
  q <- qtn_labels(qtns, ax, y_top)
  ggplot() +
    geom_vline(data = q, aes(xintercept = pos_cum), color = qtn_line_color,
               linetype = "dashed", linewidth = 0.45, alpha = 0.85) +
    geom_point(data = d, aes(pos_cum, Importance, color = chr_f), size = 0.9 * k, alpha = 0.8) +
    (if (labels) geom_label(data = q, aes(pos_cum, label_y, label = qtn_label), color = qtn_label_color,
               fill = "white", fontface = "bold", size = 2.3 * k, label.size = 0,
               label.padding = unit(0.05, "lines"))) +
    scale_color_manual(values = c("0" = chr_color_2, "1" = chr_color_1)) +
    scale_x_continuous(breaks = ax$mid, labels = ax$chr, expand = expansion(mult = 0.005)) +
    scale_y_continuous(limits = c(0, y_top), expand = expansion(mult = c(0, 0.02))) +
    labs(title = "SMRF Genome-WiFi", subtitle = subtitle, x = "Chromosome", y = "Feature importance") +
    theme_supp(12 * k)
}

panel_B <- function(rep_dir, subtitle, k = 1) {
  nd <- fread(file.path(rep_dir, "perm_distribution.csv"))
  ps <- fread(file.path(rep_dir, "perm_summary.csv"))
  t_obs <- ps$T_obs[1]
  nd[, tail_bin := T_perm >= t_obs]
  lab <- paste0("Observed statistic = ", formatC(t_obs, format = "e", digits = 2),
                "\nEmpirical P = ", formatC(ps$p_emp[1], format = "f", digits = 4))
  brks <- pretty(range(c(nd$T_perm, t_obs)), n = 30)
  ggplot(nd, aes(T_perm)) +
    geom_histogram(data = nd[tail_bin == FALSE], breaks = brks, fill = null_light, color = "white", linewidth = 0.3) +
    geom_histogram(data = nd[tail_bin == TRUE], breaks = brks, fill = null_dark, color = "white", linewidth = 0.3) +
    geom_vline(xintercept = t_obs, color = observed_color, linetype = "dashed", linewidth = 0.9) +
    annotate("label", x = Inf, y = Inf, label = lab, hjust = 1.03, vjust = 1.1, size = 3 * k,
             label.size = 0.3, fill = "white") +
    scale_x_continuous(labels = function(x) formatC(x, format = "e", digits = 0), n.breaks = 4) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.35))) +
    labs(title = "SMRF Permutation", subtitle = subtitle,
         x = "Permuted SMRF test statistic", y = "Permutation count") +
    theme_supp(12 * k) +
    theme(panel.grid.major.y = element_line(color = "grey88", linewidth = 0.4))
}

panel_C <- function(lmm, qtns, ax, bonf, subtitle, k = 1, labels = TRUE) {
  d <- add_cum(copy(lmm), ax)
  d[, chr_f := factor(chr %% 2)]
  y_top <- max(c(d$logp, bonf)) * 1.1
  q <- qtn_labels(qtns, ax, y_top)
  ggplot() +
    geom_vline(data = q, aes(xintercept = pos_cum), color = qtn_line_color,
               linetype = "dashed", linewidth = 0.45, alpha = 0.85) +
    geom_point(data = d[logp < bonf], aes(pos_cum, logp, color = chr_f), size = 0.7 * k, alpha = 0.75) +
    geom_point(data = d[logp >= bonf], aes(pos_cum, logp), color = significant_color, size = 1.1 * k) +
    geom_hline(yintercept = bonf, color = bonferroni_color, linetype = "dotted", linewidth = 0.65) +
    annotate("text", x = Inf, y = bonf, label = "Bonferroni", hjust = 1.05, vjust = -0.5,
             size = 3 * k, color = bonferroni_color) +
    (if (labels) geom_label(data = q, aes(pos_cum, label_y, label = qtn_label), color = qtn_label_color,
               fill = "white", fontface = "bold", size = 2.3 * k, label.size = 0,
               label.padding = unit(0.05, "lines"))) +
    scale_color_manual(values = c("0" = chr_color_2, "1" = chr_color_1)) +
    scale_x_continuous(breaks = ax$mid, labels = ax$chr, expand = expansion(mult = 0.005)) +
    scale_y_continuous(limits = c(3, y_top), expand = expansion(mult = c(0, 0.02))) +
    labs(title = "LMM Signals", subtitle = subtitle, x = "Chromosome",
         y = expression(bold(-log[10](italic(P))))) +
    theme_supp(12 * k)
}

# Replicate-level and per-QTN rates from maize_detection_per_rep.csv
detection_rates <- function(s) {
  l <- per_rep[scenario == s & method == "LMM"]
  m <- per_rep[scenario == s & method == "SMRF"]
  sig <- m$global_sig %in% TRUE
  ncal <- fifelse(is.na(m$n_cal), 0L, as.integer(m$n_cal))
  rows <- list(
    list("LMM\nWindow\nSig.",  l$n_window > 0,          l$n_window,       l$n_qtn),
    list("LMM\nExact\nSig.",   l$n_exact > 0,           l$n_exact,        l$n_qtn),
    list("SMRF\nWindow\nLoc.", m$n_window > 0,          m$n_window,       m$n_qtn),
    list("SMRF\nExact\nLoc.",  m$n_exact > 0,           m$n_exact,        m$n_qtn),
    list("SMRF\nWindow\nSig.", sig & m$n_window > 0,    m$n_window * sig, m$n_qtn),
    list("SMRF\nExact\nSig.",  sig & m$n_exact > 0,     m$n_exact * sig,  m$n_qtn),
    list("SMRF\nNull-cal.\nSig.", sig & ncal > 0,       ncal * sig,       m$n_qtn)
  )
  out <- rbindlist(lapply(rows, function(r) {
    if (!r[[1]] %in% names(tp_colors)) return(NULL)
    rbind(data.table(level = "replicate", Method = r[[1]], successes = sum(r[[2]]), total = length(r[[2]])),
          data.table(level = "qtn", Method = r[[1]], successes = sum(r[[3]]), total = sum(r[[4]])))
  }))
  out[, detection_rate := successes / total]
  ci <- cp_ci(out$successes, out$total)
  out[, `:=`(lower = ci$lower, upper = ci$upper)]
  out[, label_y := pmin(pmax(upper + 0.025, detection_rate + 0.045), 0.985)]
  out[, Method := factor(Method, levels = names(tp_colors))]
  out[, scenario := s]
  out
}

build_tp_panel <- function(dt, title, ylabel, k = 1) {
  ggplot(dt, aes(Method, detection_rate, fill = Method)) +
    geom_col(width = 0.70, color = "black", linewidth = 0.25) +
    geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.16, linewidth = 0.45) +
    geom_text(aes(y = label_y, label = sprintf("%.2f", detection_rate)), fontface = "bold", size = 3.2 * k) +
    scale_fill_manual(values = tp_colors, guide = "none") +
    scale_y_continuous(limits = c(0, 1.03), breaks = seq(0, 1, by = 0.2), expand = expansion(mult = c(0, 0))) +
    labs(title = title, x = NULL, y = ylabel) +
    theme_classic(base_size = 12 * k) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 12 * k),
      axis.text.x = element_text(face = "bold", size = 8 * k, color = "black"),
      axis.text.y = element_text(color = "black"),
      axis.line = element_line(color = "black", linewidth = 0.5),
      panel.grid.major.y = element_line(color = "grey90", linewidth = 0.3),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank()
    )
}

panel_D <- function(rates) {
  pA <- build_tp_panel(rates[level == "replicate"], "Replicates with at least one true positive",
                       "Replicate-level detection rate")
  pB <- build_tp_panel(rates[level == "qtn"], "Mean QTN-level detection rate", "QTN-level detection rate")
  (pA + pB + plot_layout(widths = c(1, 1))) +
    plot_annotation(tag_levels = "A", theme = theme(plot.tag = element_text(face = "bold")))
}

save_pdf <- function(p, file, w, h) ggsave(file, p, width = w, height = h, device = cairo_pdf)

## ============================================================ build
all_panels <- list(); all_rates <- list()
for (fig in names(figures)) {
  scen <- figures[[fig]]
  fig_dir <- file.path(out_dir, fig); dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
  rows <- list()
  for (s in names(scen)) {
    message(fig, ": ", s)
    title <- gsub("\n", " ", scen[[s]])
    sub <- sprintf("Maize, %s scenario, replicate %d", tolower(title), show_rep)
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
    bonf <- -log10(0.05 / n_tested)

    ax <- genome_axis(list(fi, lmm, qtns))
    pA <- panel_A(fi, qtns, ax, sub)
    pB <- panel_B(rep_dir, sub)
    pC <- panel_C(lmm, qtns, ax, bonf, sub)
    rates <- detection_rates(s); all_rates[[s]] <- rates
    pD <- panel_D(rates)

    ## each panel on its own
    save_pdf(pA, file.path(fig_dir, paste0(s, "_A_genome_wifi.pdf")), 9, 4.5)
    save_pdf(pB, file.path(fig_dir, paste0(s, "_B_permutation.pdf")), 6.5, 4.5)
    save_pdf(pC, file.path(fig_dir, paste0(s, "_C_manhattan.pdf")), 9, 4.5)
    save_pdf(pD, file.path(fig_dir, paste0(s, "_D_detection.pdf")), 12, 4.8)
    all_panels <- c(all_panels, list(list(pA, 9, 4.5), list(pB, 6.5, 4.5), list(pC, 9, 4.5), list(pD, 12, 4.8)))

    ## row of the composite: compact layout (journal width), same colours,
    ## no titles or QTN labels inside the panels (the column headers carry them)
    k <- 0.62
    strip <- theme(plot.title = element_blank(), plot.subtitle = element_blank(),
                   plot.margin = margin(4, 6, 4, 4))
    label <- ggplot() + annotate("text", x = 0, y = 0, label = scen[[s]], angle = 90,
                                 fontface = "bold", size = 3.6, lineheight = 0.9) + theme_void()
    cA <- panel_A(fi, qtns, ax, sub, k = k, labels = FALSE) + strip
    cB <- panel_B(rep_dir, sub, k = k) + strip
    cC <- panel_C(lmm, qtns, ax, bonf, sub, k = k, labels = FALSE) + strip
    tag_theme <- theme(plot.tag = element_text(face = "bold", size = 9), plot.tag.position = c(0.02, 0.98))
    cD1 <- build_tp_panel(rates[level == "replicate"], "Replicates with at least one true positive",
                          "Replicate-level detection rate", k = k) + labs(tag = "A") + tag_theme
    cD2 <- build_tp_panel(rates[level == "qtn"], "Mean QTN-level detection rate",
                          "QTN-level detection rate", k = k) + labs(tag = "B") + tag_theme
    rows[[s]] <- label + cA + cB + cC + cD1 + cD2 +
      plot_layout(widths = c(0.12, 1.3, 0.8, 1.3, 1.05, 1.05))
  }
  header <- function(t) ggplot() + labs(title = t) + theme_void() +
    theme(plot.title = element_text(face = "bold", size = 10, hjust = 0.5))
  top <- plot_spacer() + header("A  SMRF Genome-WiFi") + header("B  SMRF Permutation") +
    header("C  LMM Signals") + header("D  Detection Performance") +
    plot_layout(widths = c(0.12, 1.3, 0.8, 1.3, 2.1))
  p <- wrap_plots(c(list(top), rows), ncol = 1, heights = c(0.08, rep(1, length(rows))))
  w <- 15; h <- 0.3 + 2.9 * length(rows)
  save_pdf(p, file.path(out_dir, paste0(fig, ".pdf")), w, h)
  ggsave(file.path(out_dir, paste0(fig, ".png")), p, width = w, height = h, dpi = 600, bg = "white")
}

## every panel in one multi-page PDF
cairo_pdf(file.path(out_dir, "all_panels.pdf"), width = 12, height = 5, onefile = TRUE)
for (x in all_panels) print(x[[1]])
invisible(dev.off())
fwrite(rbindlist(all_rates), file.path(out_dir, "panel_D_rates.csv"))
message("Done: ", out_dir)
