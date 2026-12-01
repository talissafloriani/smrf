## ============================================================
## Maize weak additive LD-window inputs
## Uses PLINK BIM + QTN file
## Creates marker lists for r2 thresholds: 0.1, 0.3, 0.5, 0.7
## ============================================================

root <- "/u/talissa2/smrf_project"

scenario <- "scenario_weak_additive"

bim_file <- file.path(
  root,
  "simulation/new_scenarios",
  scenario,
  "Ames_panel.bim"
)

qtn_candidates <- list.files(
  file.path(root, "simulation/new_scenarios", scenario),
  pattern = "QTN|qtn",
  full.names = TRUE,
  recursive = TRUE
)

cat("QTN candidate files:\n")
print(qtn_candidates)

if (length(qtn_candidates) == 0) {
  stop("No QTN file found.")
}

qtn_file <- qtn_candidates[1]

cat("Using QTN file:\n")
cat(qtn_file, "\n")

bim <- read.table(bim_file, stringsAsFactors = FALSE)
colnames(bim) <- c("chr", "snp", "cm", "pos", "a1", "a2")

qtn <- read.table(
  qtn_file,
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

cat("BIM dimensions:\n")
print(dim(bim))

cat("QTN table:\n")
print(qtn)

if (!"snp" %in% colnames(qtn)) {
  stop("QTN file does not have column named 'snp'. Need inspect manually.")
}

qtn_ids <- qtn$snp

missing <- qtn_ids[!(qtn_ids %in% bim$snp)]

if (length(missing) > 0) {
  cat("Missing QTNs from BIM:\n")
  print(missing)
  stop("Some QTNs are not in the PLINK BIM.")
}

qtn_bim <- bim[match(qtn_ids, bim$snp), ]

outdir <- file.path(root, "ld_inputs", scenario)
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

write.table(
  qtn_ids,
  file = file.path(outdir, "weak_additive_qtn_ids.txt"),
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)

write.csv(
  qtn_bim,
  file = file.path(outdir, "weak_additive_qtn_bim_info.csv"),
  row.names = FALSE
)

cat("Written QTN IDs:\n")
cat(file.path(outdir, "weak_additive_qtn_ids.txt"), "\n")
cat("Written QTN BIM info:\n")
cat(file.path(outdir, "weak_additive_qtn_bim_info.csv"), "\n")
