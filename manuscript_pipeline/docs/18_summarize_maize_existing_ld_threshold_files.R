## ============================================================
## Summarize existing maize Ames LD threshold files
## ============================================================

root_dir <- "/u/talissa2/smrf_project"

out_dir <- file.path(root_dir, "coverage_comparison_maize_cassava")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

maize_total_snps <- 681257

files <- c(
  strong_0p1 = file.path(root_dir, "simulation/new_scenarios/scenario_strong_additive/LD_QTN_ALL_r2_ge_0.1_combined.csv"),
  strong_0p3 = file.path(root_dir, "simulation/new_scenarios/scenario_strong_additive/LD_QTN_ALL_r2_ge_0.3_combined.csv"),
  strong_0p5 = file.path(root_dir, "simulation/new_scenarios/scenario_strong_additive/LD_QTN_ALL_r2_ge_0.5_combined.csv"),
  strong_0p7 = file.path(root_dir, "simulation/new_scenarios/scenario_strong_additive/LD_QTN_ALL_r2_ge_0.7_combined.csv"),

  weak_0p1 = file.path(root_dir, "ld_inputs/scenario_weak_additive_global/LD_QTN_ALL_r2_ge_0.1_combined.csv"),
  weak_0p3 = file.path(root_dir, "ld_inputs/scenario_weak_additive_global/LD_QTN_ALL_r2_ge_0.3_combined.csv"),
  weak_0p5 = file.path(root_dir, "ld_inputs/scenario_weak_additive_global/LD_QTN_ALL_r2_ge_0.5_combined.csv"),
  weak_0p7 = file.path(root_dir, "ld_inputs/scenario_weak_additive_global/LD_QTN_ALL_r2_ge_0.7_combined.csv")
)

missing <- files[!file.exists(files)]
if (length(missing) > 0) {
  cat("Missing files:\n")
  print(missing)
  stop("Some maize LD files are missing.")
}

get_marker_col <- function(x) {
  candidates <- c("marker", "SNP", "snp", "ID", "id", "Marker", "variant", "VARIANT", "Target")
  hit <- candidates[candidates %in% names(x)][1]

  if (!is.na(hit)) return(hit)

  ## fallback: use first column
  names(x)[1]
}

rows <- list()
k <- 1

for (nm in names(files)) {
  f <- files[[nm]]

  x <- read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)

  marker_col <- get_marker_col(x)

  architecture <- ifelse(grepl("^strong", nm), "Strong additive", "Weak additive")

  threshold <- ifelse(
    grepl("0p1", nm), 0.1,
    ifelse(
      grepl("0p3", nm), 0.3,
      ifelse(grepl("0p5", nm), 0.5, 0.7)
    )
  )

  markers <- unique(x[[marker_col]])
  markers <- markers[!is.na(markers) & markers != ""]

  rows[[k]] <- data.frame(
    panel = "Maize Ames",
    architecture = architecture,
    r2_threshold = threshold,
    n_snps_in_ld = length(markers),
    total_snps_evaluated = maize_total_snps,
    proportion_snps_in_ld = length(markers) / maize_total_snps,
    marker_column_used = marker_col,
    source_file = f,
    stringsAsFactors = FALSE
  )

  k <- k + 1
}

maize_ld <- do.call(rbind, rows)

maize_ld <- maize_ld[order(maize_ld$architecture, maize_ld$r2_threshold), ]

write.csv(
  maize_ld,
  file.path(out_dir, "maize_existing_ld_threshold_summary.csv"),
  row.names = FALSE
)

cat("===== maize LD threshold summary =====\n")
print(maize_ld)

cat("\nWrote:\n")
cat(file.path(out_dir, "maize_existing_ld_threshold_summary.csv"), "\n")
