## ============================================================
## Summarize SNPs in LD with simulated QTNs
## Input columns:
## marker, max_r2_to_qtn, source_file
## ============================================================

root_dir <- "/u/talissa2/smrf_project"

infile <- file.path(
  root_dir,
  "coverage_comparison_maize_cassava",
  "available_qtn_ld_tagging_summaries.csv"
)

out_dir <- file.path(root_dir, "coverage_comparison_maize_cassava")

if (!file.exists(infile)) {
  stop("Missing input file: ", infile)
}

x <- read.csv(infile, check.names = FALSE, stringsAsFactors = FALSE)

required <- c("marker", "max_r2_to_qtn", "source_file")
missing_cols <- setdiff(required, names(x))
if (length(missing_cols) > 0) {
  stop("Missing columns: ", paste(missing_cols, collapse = ", "))
}

x$r2_to_qtn <- as.numeric(x$max_r2_to_qtn)

x$panel <- ifelse(
  grepl("cassava", x$source_file, ignore.case = TRUE),
  "Cassava MAF005plus",
  "Maize Ames"
)

x$architecture <- ifelse(
  grepl("strong", x$source_file, ignore.case = TRUE),
  "Strong additive",
  ifelse(
    grepl("weak", x$source_file, ignore.case = TRUE),
    "Weak additive",
    "Unknown"
  )
)

x$source_basename <- basename(x$source_file)

thresholds <- c(0.1, 0.3, 0.5, 0.7)

summary_rows <- list()
k <- 1

groups <- unique(x[, c("panel", "architecture", "source_file")])

for (i in seq_len(nrow(groups))) {
  panel_i <- groups$panel[i]
  arch_i <- groups$architecture[i]
  source_i <- groups$source_file[i]

  xi <- x[x$panel == panel_i &
          x$architecture == arch_i &
          x$source_file == source_i, ]

  for (thr in thresholds) {
    summary_rows[[k]] <- data.frame(
      panel = panel_i,
      architecture = arch_i,
      r2_threshold = thr,
      n_snps_in_ld = sum(xi$r2_to_qtn >= thr, na.rm = TRUE),
      total_snps_evaluated = nrow(xi),
      proportion_snps_in_ld = mean(xi$r2_to_qtn >= thr, na.rm = TRUE),
      max_r2_observed = max(xi$r2_to_qtn, na.rm = TRUE),
      median_r2_observed = median(xi$r2_to_qtn, na.rm = TRUE),
      mean_r2_observed = mean(xi$r2_to_qtn, na.rm = TRUE),
      source_file = source_i,
      stringsAsFactors = FALSE
    )
    k <- k + 1
  }
}

ld_threshold_summary <- do.call(rbind, summary_rows)

write.csv(
  ld_threshold_summary,
  file.path(out_dir, "qtn_ld_threshold_summary_by_panel_architecture.csv"),
  row.names = FALSE
)

## Compact version collapsed over source_file, keeping panel + architecture
compact_rows <- list()
k <- 1

groups2 <- unique(x[, c("panel", "architecture")])

for (i in seq_len(nrow(groups2))) {
  panel_i <- groups2$panel[i]
  arch_i <- groups2$architecture[i]

  xi <- x[x$panel == panel_i & x$architecture == arch_i, ]

  for (thr in thresholds) {
    compact_rows[[k]] <- data.frame(
      panel = panel_i,
      architecture = arch_i,
      r2_threshold = thr,
      n_snps_in_ld = sum(xi$r2_to_qtn >= thr, na.rm = TRUE),
      total_snps_evaluated = nrow(xi),
      proportion_snps_in_ld = mean(xi$r2_to_qtn >= thr, na.rm = TRUE),
      max_r2_observed = max(xi$r2_to_qtn, na.rm = TRUE),
      median_r2_observed = median(xi$r2_to_qtn, na.rm = TRUE),
      mean_r2_observed = mean(xi$r2_to_qtn, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
    k <- k + 1
  }
}

compact_summary <- do.call(rbind, compact_rows)

write.csv(
  compact_summary,
  file.path(out_dir, "qtn_ld_threshold_summary_compact.csv"),
  row.names = FALSE
)

cat("\n===== Compact LD threshold summary =====\n")
print(compact_summary)

cat("\nWrote:\n")
cat(file.path(out_dir, "qtn_ld_threshold_summary_by_panel_architecture.csv"), "\n")
cat(file.path(out_dir, "qtn_ld_threshold_summary_compact.csv"), "\n")
