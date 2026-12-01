#!/usr/bin/env Rscript

scenario_dir <- "MRF_scripts_complete/simulation/dominance_scenario_AMES_panel"
plink_prefix <- file.path(scenario_dir, "Ames_panel")
out_dir <- "gemma_runs/dominance/pheno"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

fam_file <- paste0(plink_prefix, ".fam")

if (!file.exists(fam_file)) {
  stop("FAM file not found: ", fam_file)
}

fam <- read.table(
  fam_file,
  header = FALSE,
  stringsAsFactors = FALSE
)

fam_iid <- as.character(fam[[2]])

cat("Number of individuals in FAM:", length(fam_iid), "\n")

pheno_files <- Sys.glob(file.path(
  scenario_dir,
  "Simulated_Data_Rep*_Herit_0.99.txt"
))

if (length(pheno_files) == 0) {
  stop("No phenotype files found")
}

cat("Number of phenotype files found:", length(pheno_files), "\n")

for (pheno_file in pheno_files) {

  rep_id <- sub(".*Simulated_Data_Rep([0-9]+)_Herit_0.99\\.txt$", "\\1", pheno_file)
  rep_id <- as.integer(rep_id)

  pheno <- read.table(
    pheno_file,
    header = TRUE,
    sep = "\t",
    stringsAsFactors = FALSE
  )

  # Phenotype file:
  # column 1 = sample ID with dots
  # column 2 = trait value
  pheno_iid <- as.character(pheno[[1]])
  pheno_y <- as.numeric(pheno[[2]])

  # Convert phenotype IDs from dot format to FAM colon format
  pheno_iid_fixed <- gsub("\\.", ":", pheno_iid)

  idx <- match(fam_iid, pheno_iid_fixed)

  if (any(is.na(idx))) {
    missing_ids <- fam_iid[is.na(idx)]
    cat("Missing IDs in phenotype file:", pheno_file, "\n")
    print(head(missing_ids, 20))

    cat("\nExample FAM IDs:\n")
    print(head(fam_iid, 10))

    cat("\nExample fixed phenotype IDs:\n")
    print(head(pheno_iid_fixed, 10))

    stop("Some FAM IDs were not found in phenotype file after replacing dots with colons.")
  }

  y_ordered <- pheno_y[idx]

  if (length(y_ordered) != length(fam_iid)) {
    stop("Phenotype length does not match FAM length.")
  }

  out_file <- file.path(out_dir, sprintf("rep_%03d.phen", rep_id))

  write.table(
    y_ordered,
    file = out_file,
    row.names = FALSE,
    col.names = FALSE,
    quote = FALSE,
    sep = "\t"
  )

  cat("Saved:", out_file, "\n")
}

cat("Done preparing GEMMA phenotype files.\n")
