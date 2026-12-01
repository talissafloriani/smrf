## ============================================================
## Create HapMap subsets for maize weak additive GLOBAL LD SMRF
## ============================================================

root <- "/u/talissa2/smrf_project"

hapmap_file <- file.path(root, "Ames_Data/Ames_panel.hmp.txt")
outdir <- file.path(root, "simulation/new_scenarios/scenario_weak_additive")
ld_dir <- file.path(root, "ld_inputs/scenario_weak_additive_global/snp_lists")

tags <- c("0p1", "0p3", "0p5", "0p7")

cat("Reading HapMap:\n", hapmap_file, "\n")
hm <- read.table(
  hapmap_file,
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE,
  quote = "",
  comment.char = ""
)

cat("HapMap dimensions:\n")
print(dim(hm))

if (!"rs#" %in% colnames(hm)) {
  stop("HapMap does not have rs# column.")
}

summary_list <- list()

for (tag in tags) {
  extract_file <- file.path(ld_dir, paste0("extract_r2_", tag, ".txt"))

  cat("\n==============================\n")
  cat("tag:", tag, "\n")
  cat("extract file:", extract_file, "\n")

  keep <- readLines(extract_file)
  keep <- unique(keep)

  hm_sub <- hm[hm[["rs#"]] %in% keep, , drop = FALSE]

  missing <- setdiff(keep, hm_sub[["rs#"]])

  cat("markers requested:", length(keep), "\n")
  cat("markers found in HapMap:", nrow(hm_sub), "\n")
  cat("markers missing:", length(missing), "\n")

  if (nrow(hm_sub) == 0) {
    stop("No markers found for tag ", tag)
  }

  out_file <- file.path(
    outdir,
    paste0("Ames_panel_weak_additive_global_ld_r2_", tag, ".hmp.txt")
  )

  write.table(
    hm_sub,
    file = out_file,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  summary_list[[tag]] <- data.frame(
    tag = tag,
    requested = length(keep),
    found = nrow(hm_sub),
    missing = length(missing),
    hapmap_file = out_file,
    stringsAsFactors = FALSE
  )

  cat("written:", out_file, "\n")
}

summary_df <- do.call(rbind, summary_list)
summary_file <- file.path(
  root,
  "ld_inputs/scenario_weak_additive_global/scenario_weak_additive_global_ld_hapmap_summary.csv"
)

write.csv(summary_df, summary_file, row.names = FALSE)

cat("\nSummary written:\n")
cat(summary_file, "\n")
print(summary_df)
