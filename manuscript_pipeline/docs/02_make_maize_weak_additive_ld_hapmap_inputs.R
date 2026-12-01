## ============================================================
## Make HapMap inputs for SMRF maize weak additive LD windows
## ============================================================

root <- "/u/talissa2/smrf_project"
scenario <- "scenario_weak_additive"

hmp_file <- file.path(root, "Ames_Data/Ames_panel.hmp.txt")
ld_dir <- file.path(root, "ld_inputs", scenario)
outdir <- file.path(root, "simulation/new_scenarios", scenario)

tags <- c("0p1", "0p3", "0p5", "0p7")

cat("Reading HapMap:\n")
cat(hmp_file, "\n")

hmp <- read.table(
  hmp_file,
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE,
  quote = "",
  comment.char = ""
)

cat("HapMap dimensions:\n")
print(dim(hmp))

if (!"rs#" %in% colnames(hmp)) {
  stop("HapMap does not have rs# column.")
}

summary_list <- list()

for (tag in tags) {
  extract_file <- file.path(
    ld_dir,
    paste0("scenario_weak_additive_ld_r2_", tag, "_extract_ids.txt")
  )

  ids <- readLines(extract_file)

  cat("\n==============================\n")
  cat("tag:", tag, "\n")
  cat("markers requested:", length(ids), "\n")

  keep <- hmp[["rs#"]] %in% ids
  hmp_sub <- hmp[keep, , drop = FALSE]

  cat("markers kept:", nrow(hmp_sub), "\n")

  missing_ids <- ids[!(ids %in% hmp[["rs#"]])]

  if (length(missing_ids) > 0) {
    cat("Missing IDs from HapMap:\n")
    print(missing_ids)
    stop("Some LD markers were not found in HapMap.")
  }

  out_file <- file.path(
    outdir,
    paste0("Ames_panel_weak_additive_ld_r2_", tag, ".hmp.txt")
  )

  write.table(
    hmp_sub,
    file = out_file,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  summary_list[[tag]] <- data.frame(
    tag = tag,
    n_requested = length(ids),
    n_kept = nrow(hmp_sub),
    hapmap_file = out_file,
    stringsAsFactors = FALSE
  )

  cat("Written:", out_file, "\n")
}

summary_df <- do.call(rbind, summary_list)

summary_file <- file.path(
  ld_dir,
  "scenario_weak_additive_ld_hapmap_summary.csv"
)

write.csv(summary_df, summary_file, row.names = FALSE)

cat("\nSummary written:\n")
cat(summary_file, "\n")
print(summary_df)
