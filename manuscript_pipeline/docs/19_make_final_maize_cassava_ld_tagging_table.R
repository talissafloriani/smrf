## ============================================================
## Combine cassava and maize LD tagging summaries
## ============================================================

root_dir <- "/u/talissa2/smrf_project"
out_dir <- file.path(root_dir, "coverage_comparison_maize_cassava")

cassava_file <- file.path(out_dir, "qtn_ld_threshold_summary_compact.csv")
maize_file <- file.path(out_dir, "maize_existing_ld_threshold_summary.csv")

if (!file.exists(cassava_file)) stop("Missing cassava summary: ", cassava_file)
if (!file.exists(maize_file)) stop("Missing maize summary: ", maize_file)

cassava <- read.csv(cassava_file, check.names = FALSE, stringsAsFactors = FALSE)
maize <- read.csv(maize_file, check.names = FALSE, stringsAsFactors = FALSE)

cassava2 <- cassava[, c(
  "panel",
  "architecture",
  "r2_threshold",
  "n_snps_in_ld",
  "total_snps_evaluated",
  "proportion_snps_in_ld"
)]

maize2 <- maize[, c(
  "panel",
  "architecture",
  "r2_threshold",
  "n_snps_in_ld",
  "total_snps_evaluated",
  "proportion_snps_in_ld"
)]

final <- rbind(cassava2, maize2)

final$percent_snps_in_ld <- 100 * final$proportion_snps_in_ld

final <- final[order(
  final$architecture,
  final$r2_threshold,
  final$panel
), ]

write.csv(
  final,
  file.path(out_dir, "final_maize_cassava_qtn_ld_tagging_table.csv"),
  row.names = FALSE
)

cat("===== final maize-cassava QTN LD tagging table =====\n")
print(final)

cat("\nWrote:\n")
cat(file.path(out_dir, "final_maize_cassava_qtn_ld_tagging_table.csv"), "\n")
