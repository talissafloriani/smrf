#!/usr/bin/env Rscript
# Main-text summary tables with exact 95% intervals.
#
# Usage:
#   Rscript revision/R/make_main_tables.R <output_dir>
# Reads revision/output/{maize,cassava}_detection_summary.csv (from run_detection_summary.R)
# and writes main_tables.tex (LaTeX tables for the manuscript) and main_tables.csv.

suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args)) args[1] else "revision/output"
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
inp <- file.path(here, "..", "output")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

labels <- c(null = "Null", strong_additive = "Strong additive", weak_additive = "Weak additive",
            strong_dominance = "Strong dominance (2 QTNs)", strong_dominance_4 = "Strong dominance (4 QTNs)$^a$",
            weak_dominance = "Weak dominance", epistasis = "Epistasis", combined = "Combined",
            extreme_rare_additive = "Rare additive", extreme_rare_strong_additive = "Rare strong additive$^b$")

# Maize scenarios whose QTN file does not match the phenotypes that were analysed:
# neither the LMM nor SMRF signal falls near the listed QTNs (checked on replicate 1),
# so QTN-based rates are withheld until the right QTN file is recovered from the cluster.
qtn_check <- c("strong_dominance", "extreme_rare_strong_additive")
qtn_free <- c("global test significant", "any Bonferroni-significant SNP")

fmt <- function(d, s, m, meth, check = character(0)) {
  if (s %in% check && !m %in% qtn_free) return("$\\dagger$")
  r <- d[scenario == s & metric == m & method == meth]
  if (!nrow(r) || is.na(r$rate[1])) return("--")
  sprintf("%.2f (%.2f--%.2f)", r$rate[1], r$ci_lower[1], r$ci_upper[1])
}
build <- function(d, cols, check = character(0), lab = labels) {
  sc <- intersect(names(lab), unique(d$scenario))
  t <- rbindlist(lapply(sc, function(s) {
    as.data.table(c(list(Scenario = lab[[s]]),
                    setNames(lapply(cols, function(cl) fmt(d, s, cl[1], cl[2], check)), names(cols))))
  }))
  t
}
to_tex <- function(t, caption, label, notes) {
  hdr <- paste(gsub("\n", " ", names(t)), collapse = " & ")
  body <- apply(t, 1, function(r) paste(r, collapse = " & "))
  c("\\begin{table}[h]", "\\centering", sprintf("\\caption{%s}", caption), sprintf("\\label{%s}", label),
    "\\small", sprintf("\\begin{tabular}{l%s}", strrep("c", ncol(t) - 1)), "\\hline",
    paste0(hdr, " \\\\"), "\\hline", paste0(body, " \\\\"), "\\hline", "\\end{tabular}",
    sprintf("\\par\\footnotesize %s", notes), "\\end{table}", "")
}

maize <- fread(file.path(inp, "maize_detection_summary.csv"))
cassava <- fread(file.path(inp, "cassava_detection_summary.csv"))

t1 <- build(maize, list(
  "SMRF global test significant" = c("global test significant", "SMRF"),
  "LMM any significant SNP" = c("any Bonferroni-significant SNP", "LMM"),
  "SMRF significant, FI $>$ 0 within 1 Mb" = c("significant and FI > 0 within 1 Mb of any QTN", "SMRF"),
  "LMM significant SNP within 1 Mb" = c("significant SNP within 1 Mb of any QTN", "LMM")), check = qtn_check)

t2 <- build(maize[scenario != "null"], list(
  "SMRF FI $>$ 0 within 1 Mb" = c("per-QTN: significant and FI > 0 within 1 Mb", "SMRF"),
  "SMRF null-calibrated" = c("per-QTN: significant and window FI above null 95th percentile", "SMRF"),
  "SMRF exact QTN" = c("per-QTN: significant and FI > 0", "SMRF"),
  "LMM within 1 Mb" = c("per-QTN: significant SNP within 1 Mb", "LMM"),
  "LMM exact QTN" = c("per-QTN: QTN significant", "LMM")), check = qtn_check)

cassava_labels <- labels; cassava_labels["strong_dominance"] <- "Strong dominance"
t3 <- build(cassava, list(
  "SMRF FI $>$ 0 within 1 Mb" = c("per-QTN: FI > 0 within 1 Mb (no test)", "SMRF"),
  "SMRF exact QTN" = c("per-QTN: FI > 0 (no test)", "SMRF"),
  "LMM any significant SNP" = c("any Bonferroni-significant SNP", "LMM"),
  "LMM within 1 Mb" = c("per-QTN: significant SNP within 1 Mb", "LMM"),
  "LMM exact QTN" = c("per-QTN: QTN significant", "LMM")), lab = cassava_labels)

common <- "Values are proportions with exact (Clopper--Pearson) 95\\% confidence intervals. SMRF uses $\\alpha = 0.05$ for the global permutation test; the LMM uses a Bonferroni-corrected $\\alpha = 0.05$."
dag <- "$\\dagger$Withheld: the QTN file on record does not match the analysed phenotypes; being checked."
tex <- c(
  to_tex(t1, "Replicate-level detection in maize (100 replicates per scenario).", "tab:maize-replicate",
         paste(common, dag, "$^a$24 of 100 replicates completed. $^b$97 of 100 replicates completed.")),
  to_tex(t2, "Per-QTN localization in maize: share of QTN $\\times$ replicate pairs detected.", "tab:maize-qtn",
         paste(common, dag, "SMRF rates count a QTN only in replicates where the global test is significant. The null-calibrated rate requires the largest FI within 1 Mb of the QTN to exceed the 95th percentile of the same quantity across the 100 null replicates.")),
  to_tex(t3, "Detection in cassava (100 replicates per scenario).", "tab:cassava",
         paste(common, "SMRF rates use feature importance only, because the permutation test was run on one replicate per scenario."))
)
writeLines(tex, file.path(out_dir, "main_tables.tex"))
fwrite(rbind(cbind(table = "maize_replicate", t1), cbind(table = "maize_per_qtn", t2),
             cbind(table = "cassava", t3), fill = TRUE), file.path(out_dir, "main_tables.csv"))
print(t1); print(t2); print(t3)

## ------------------------------------------------------------ compact tables for the main text
# Shorter versions of the tables above, in the revision colour (\\rev, defined in the preamble as
# \\newcommand{\\rev}[1]{\\textcolor{blue}{#1}}; xcolor is already loaded by the manuscript).
short <- function(d, s, m, meth, check = character(0)) {
  if (s %in% check && !m %in% qtn_free) return("$\\dagger$")
  r <- d[scenario == s & metric == m & method == meth]
  if (!nrow(r) || is.na(r$rate[1])) return("--")
  sprintf("%.2f {\\scriptsize[%.2f, %.2f]}", r$rate[1], r$ci_lower[1], r$ci_upper[1])
}
compact_rows <- function(d, cols, sc, lab, check = character(0)) {
  vapply(sc, function(s) paste(c(lab[[s]], vapply(cols, function(cl) short(d, s, cl[1], cl[2], check), "")),
                               collapse = " & "), "")
}
mz_cols <- list(c("global test significant", "SMRF"),
                c("per-QTN: significant and window FI above null 95th percentile", "SMRF"),
                c("any Bonferroni-significant SNP", "LMM"),
                c("per-QTN: significant SNP within 1 Mb", "LMM"))
cs_cols <- list(c("per-QTN: FI > 0 within 1 Mb (no test)", "SMRF"),
                c("any Bonferroni-significant SNP", "LMM"),
                c("per-QTN: significant SNP within 1 Mb", "LMM"))
mz_sc <- intersect(names(labels), unique(maize$scenario))
cs_sc <- intersect(names(cassava_labels), unique(cassava$scenario))
compact <- c(
  "\\begin{table}[h]", "\\color{blue}", "\\centering",
  "\\caption{Detection rates over 100 simulated traits per scenario, with exact 95\\% confidence intervals in brackets.}",
  "\\label{tab:detection-summary}", "\\small",
  "\\begin{tabular}{lcccc}", "\\toprule",
  " & \\multicolumn{2}{c}{SMRF} & \\multicolumn{2}{c}{LMM} \\\\",
  "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}",
  "Scenario & Global test & QTN localized$^c$ & Any SNP & QTN localized$^d$ \\\\",
  "\\midrule", "\\multicolumn{5}{l}{\\textit{Maize}} \\\\",
  paste0(compact_rows(maize, mz_cols, mz_sc, labels, qtn_check), " \\\\"),
  "\\midrule", "\\multicolumn{5}{l}{\\textit{Cassava}$^e$} \\\\",
  paste0(vapply(cs_sc, function(s) paste(c(cassava_labels[[s]], "--",
         vapply(cs_cols, function(cl) short(cassava, s, cl[1], cl[2]), "")), collapse = " & "), ""), " \\\\"),
  "\\bottomrule", "\\end{tabular}",
  paste("\\par\\footnotesize SMRF: global permutation test at $\\alpha = 0.05$. LMM: any SNP significant after Bonferroni correction.",
        "$^a$24 of 100 replicates completed. $^b$97 of 100 replicates completed.",
        "$^c$Share of QTN $\\times$ replicate pairs where the global test is significant and the largest FI within $\\pm$1 Mb of the QTN exceeds the 95th percentile of the same quantity across the null replicates.",
        "$^d$Share of QTN $\\times$ replicate pairs with a significant SNP within $\\pm$1 Mb of the QTN.",
        "$^e$Cassava SMRF column gives the share of QTN $\\times$ replicate pairs with FI $>$ 0 within $\\pm$1 Mb, without the global test or null calibration.",
        "$\\dagger$Withheld while the QTN file is being checked."),
  "\\end{table}")
writeLines(compact, file.path(out_dir, "main_tables_compact.tex"))
