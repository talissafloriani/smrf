## ============================================================
## Summarize all available QTN LD-tagging files:
## maize Ames + cassava MAF005plus
## ============================================================

root_dir <- "/u/talissa2/smrf_project"
out_dir <- file.path(root_dir, "coverage_comparison_maize_cassava")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

files <- system(
  "find . -name 'global_ld_all_markers_max_r2_to_qtn.csv' 2>/dev/null | sort",
  intern = TRUE
)

files <- sub("^\\./", "", files)
files <- file.path(root_dir, files)

if (length(files) == 0) {
  stop("No global_ld_all_markers_max_r2_to_qtn.csv files found.")
}

cat("===== files found =====\n")
print(files)

read_one <- function(f) {
  x <- read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
  x$source_file <- f
  x
}

x <- do.call(rbind, lapply(files, read_one))

if (!"max_r2_to_qtn" %in% names(x)) {
  stop("Expected column max_r2_to_qtn not found. Columns are: ", paste(names(x), collapse = ", "))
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

thresholds <- c(0.1, 0.3, 0.5, 0.7)

summary_rows <- list()
k <- 1

groups <- unique(x[, c("panel", "architecture", "source_file")])

for (i in seq_len(nrow(groups))) {
  panel_i <- groups$panel[i]
  arch_i <- groups$architecture[i]
  source_i <- groups$source_file[i]

  xi <- x[
    x$panel == panel_i &
    x$architecture == arch_i &
    x$source_file == source_i,
  ]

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

summary_by_file <- do.call(rbind, summary_rows)

write.csv(
  summary_by_file,
  file.path(out_dir, "qtn_ld_threshold_summary_all_by_file.csv"),
  row.names = FALSE
)

## Compact by panel + architecture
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

compact_summary <- compact_summary[order(
  compact_summary$architecture,
  compact_summary$r2_threshold,
  compact_summary$panel
), ]

write.csv(
  compact_summary,
  file.path(out_dir, "qtn_ld_threshold_summary_maize_cassava_compact.csv"),
  row.names = FALSE
)

cat("\n===== compact maize-cassava LD threshold summary =====\n")
print(compact_summary)

cat("\nWrote:\n")
cat(file.path(out_dir, "qtn_ld_threshold_summary_maize_cassava_compact.csv"), "\n")
cat(file.path(out_dir, "qtn_ld_threshold_summary_all_by_file.csv"), "\n")
