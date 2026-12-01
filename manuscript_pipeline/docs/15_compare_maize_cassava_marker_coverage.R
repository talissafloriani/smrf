## ============================================================
## Compare maize Ames vs cassava MAF005plus marker coverage
## ============================================================

.libPaths(c("~/smrf_project/Rlibs", .libPaths()))

suppressPackageStartupMessages({
  library(data.table)
})

root_dir <- "/u/talissa2/smrf_project"

out_dir <- file.path(root_dir, "coverage_comparison_maize_cassava")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

## ------------------------------------------------------------
## User paths
## ------------------------------------------------------------

cassava_bim <- file.path(
  root_dir,
  "gemma_runs/cassava/plink_MAF005plus/cassava_Iragaba_MAF005plus_missing50.bim"
)

cassava_fam <- file.path(
  root_dir,
  "gemma_runs/cassava/plink_MAF005plus/cassava_Iragaba_MAF005plus_missing50.fam"
)

cassava_X_rds <- file.path(
  root_dir,
  "cassava_project/data/MAF005plus/cassava_genotype_numeric_additive_MAF005plus.rds"
)

## Try common Ames PLINK paths
maize_bim_candidates <- c(
  file.path(root_dir, "MRF_scripts_complete/simulation/dominance_scenario_AMES_panel/Ames_panel.bim")
)

maize_fam_candidates <- sub("\\.bim$", ".fam", maize_bim_candidates)

maize_bim <- maize_bim_candidates[file.exists(maize_bim_candidates)][1]
maize_fam <- maize_fam_candidates[file.exists(maize_fam_candidates)][1]

if (is.na(maize_bim)) {
  stop("Could not find maize Ames .bim file. Check maize_bim_candidates in this script.")
}

if (!file.exists(cassava_bim)) stop("Missing cassava BIM: ", cassava_bim)
if (!file.exists(cassava_fam)) stop("Missing cassava FAM: ", cassava_fam)
if (!file.exists(cassava_X_rds)) stop("Missing cassava X RDS: ", cassava_X_rds)

cat("Cassava BIM:", cassava_bim, "\n")
cat("Maize BIM:", maize_bim, "\n")

## ------------------------------------------------------------
## Read BIM files
## BIM columns: chr, marker, cm, pos, allele1, allele2
## ------------------------------------------------------------

read_bim <- function(path, panel) {
  x <- fread(path, header = FALSE)
  setnames(x, c("chr", "marker", "cm", "pos", "allele1", "allele2"))
  x[, panel := panel]
  x[, chr := as.character(chr)]
  x[, pos := as.numeric(pos)]
  x
}

cassava_bim_dt <- read_bim(cassava_bim, "Cassava MAF005plus")
maize_bim_dt <- read_bim(maize_bim, "Maize Ames")

bim_all <- rbindlist(list(cassava_bim_dt, maize_bim_dt), use.names = TRUE, fill = TRUE)

## ------------------------------------------------------------
## 1. Genome/physical marker span and marker density
## ------------------------------------------------------------

chr_summary <- bim_all[
  ,
  .(
    n_markers = .N,
    min_pos = min(pos, na.rm = TRUE),
    max_pos = max(pos, na.rm = TRUE),
    marker_span_bp = max(pos, na.rm = TRUE) - min(pos, na.rm = TRUE) + 1
  ),
  by = .(panel, chr)
]

chr_summary[, marker_span_Mb := marker_span_bp / 1e6]
chr_summary[, markers_per_Mb := n_markers / marker_span_Mb]

panel_summary <- chr_summary[
  ,
  .(
    n_chromosomes = .N,
    total_markers = sum(n_markers),
    total_marker_span_Mb = sum(marker_span_Mb),
    mean_markers_per_Mb = mean(markers_per_Mb),
    median_markers_per_Mb = median(markers_per_Mb),
    min_chr_markers_per_Mb = min(markers_per_Mb),
    max_chr_markers_per_Mb = max(markers_per_Mb)
  ),
  by = panel
]

fwrite(chr_summary, file.path(out_dir, "marker_density_by_chromosome.csv"))
fwrite(panel_summary, file.path(out_dir, "marker_density_panel_summary.csv"))

## ------------------------------------------------------------
## 2. SNP distribution across chromosomes
## ------------------------------------------------------------

chr_prop <- copy(chr_summary)
chr_prop[
  ,
  prop_markers := n_markers / sum(n_markers),
  by = panel
]

fwrite(chr_prop, file.path(out_dir, "snp_distribution_by_chromosome.csv"))

## ------------------------------------------------------------
## 3. Cassava missingness from RDS
## ------------------------------------------------------------

cat("Reading cassava genotype matrix for missingness...\n")
cassava_X <- readRDS(cassava_X_rds)

cassava_marker_missing <- data.table(
  panel = "Cassava MAF005plus",
  marker = colnames(cassava_X),
  missing_rate = colMeans(is.na(cassava_X))
)

cassava_sample_missing <- data.table(
  panel = "Cassava MAF005plus",
  sample = rownames(cassava_X),
  missing_rate = rowMeans(is.na(cassava_X))
)

cassava_missing_summary <- data.table(
  panel = "Cassava MAF005plus",
  marker_missing_mean = mean(cassava_marker_missing$missing_rate),
  marker_missing_median = median(cassava_marker_missing$missing_rate),
  marker_missing_q95 = as.numeric(quantile(cassava_marker_missing$missing_rate, 0.95)),
  marker_missing_max = max(cassava_marker_missing$missing_rate),
  sample_missing_mean = mean(cassava_sample_missing$missing_rate),
  sample_missing_median = median(cassava_sample_missing$missing_rate),
  sample_missing_q95 = as.numeric(quantile(cassava_sample_missing$missing_rate, 0.95)),
  sample_missing_max = max(cassava_sample_missing$missing_rate)
)

fwrite(cassava_marker_missing, file.path(out_dir, "cassava_marker_missingness.csv"))
fwrite(cassava_sample_missing, file.path(out_dir, "cassava_sample_missingness.csv"))
fwrite(cassava_missing_summary, file.path(out_dir, "cassava_missingness_summary.csv"))

## ------------------------------------------------------------
## 4. Existing LD-tagging summaries, if available
## ------------------------------------------------------------

ld_files <- c(
  file.path(root_dir, "cassava_project/data/global_ld_windows_MAF005plus/cassava_MAF005plus_matched_strong_additive/global_ld_all_markers_max_r2_to_qtn.csv"),
  file.path(root_dir, "cassava_project/data/global_ld_windows_MAF005plus/cassava_MAF005plus_matched_weak_additive/global_ld_all_markers_max_r2_to_qtn.csv"),
  file.path(root_dir, "ld_inputs/scenario_strong_additive_global/global_ld_all_markers_max_r2_to_qtn.csv"),
  file.path(root_dir, "ld_inputs/scenario_weak_additive_global/global_ld_all_markers_max_r2_to_qtn.csv")
)

ld_files <- ld_files[file.exists(ld_files)]

if (length(ld_files) > 0) {
  ld_list <- lapply(ld_files, function(f) {
    x <- fread(f)
    x[, source_file := f]
    x
  })
  ld_all <- rbindlist(ld_list, use.names = TRUE, fill = TRUE)
  fwrite(ld_all, file.path(out_dir, "available_qtn_ld_tagging_summaries.csv"))
} else {
  cat("No existing LD tagging summary files found.\n")
}

## ------------------------------------------------------------
## Print compact summaries
## ------------------------------------------------------------

cat("\n===== PANEL MARKER SUMMARY =====\n")
print(panel_summary)

cat("\n===== CASSAVA MISSINGNESS SUMMARY =====\n")
print(cassava_missing_summary)

cat("\nOutput directory:\n")
cat(out_dir, "\n")
