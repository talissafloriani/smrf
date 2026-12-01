#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 2) {
  stop("Usage: Rscript prepare_gemma_pheno_from_simulated_files.R <scenario_dir> <gemma_out_dir>")
}

scenario_dir <- args[1]
gemma_out_dir <- args[2]

plink_prefix <- file.path(gemma_out_dir, "plink", "Ames_panel")
pheno_out_dir <- file.path(gemma_out_dir, "pheno")

dir.create(pheno_out_dir, recursive = TRUE, showWarnings = FALSE)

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

cat("Scenario dir:", scenario_dir, "\n")
cat("GEMMA out dir:", gemma_out_dir, "\n")
cat("Number of individuals in FAM:", length(fam_iid), "\n")

pheno_files <- c(
  Sys.glob(file.path(scenario_dir, "Simulated_Data_Rep*_Herit_*.txt")),
  Sys.glob(file.path(scenario_dir, "Simulated_Data__Rep*_Herit_*.txt"))
)

pheno_files <- unique(pheno_files)

if (length(pheno_files) == 0) {
  stop("No phenotype files found in: ", scenario_dir)
}

cat("Number of phenotype files found:", length(pheno_files), "\n")

for (pheno_file in pheno_files) {
  
  rep_id <- sub(".*Simulated_Data_+Rep([0-9]+)_Herit_.*\\.txt$", "\\1", pheno_file)
  rep_id <- as.integer(rep_id)
  
  pheno <- read.table(
    pheno_file,
    header = TRUE,
    sep = "\t",
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  
  pheno_iid <- as.character(pheno[[1]])
  pheno_y <- as.numeric(pheno[[2]])
  
  pheno_iid_dot <- gsub(":", ".", pheno_iid)
  pheno_iid_colon <- gsub("\\.", ":", pheno_iid)
  
  overlap_raw <- sum(fam_iid %in% pheno_iid)
  overlap_dot <- sum(fam_iid %in% pheno_iid_dot)
  overlap_colon <- sum(fam_iid %in% pheno_iid_colon)
  
  overlaps <- c(raw = overlap_raw, dot = overlap_dot, colon = overlap_colon)
  best <- names(which.max(overlaps))
  
  if (best == "raw") {
    ids_for_match <- pheno_iid
  } else if (best == "dot") {
    ids_for_match <- pheno_iid_dot
  } else {
    ids_for_match <- pheno_iid_colon
  }
  
  cat("Rep", rep_id, "ID overlap selected:", best, "=", max(overlaps), "\n")
  
  idx <- match(fam_iid, ids_for_match)
  
  if (any(is.na(idx))) {
    missing_ids <- fam_iid[is.na(idx)]
    cat("Missing IDs in phenotype file:", pheno_file, "\n")
    print(head(missing_ids, 20))
    stop("Some FAM IDs were not found in phenotype file.")
  }
  
  y_ordered <- pheno_y[idx]
  
  if (length(y_ordered) != length(fam_iid)) {
    stop("Phenotype length does not match FAM length.")
  }
  
  if (any(is.na(y_ordered))) {
    stop("Missing phenotype values after ordering for replicate ", rep_id)
  }
  
  out_file <- file.path(pheno_out_dir, sprintf("rep_%03d.phen", rep_id))
  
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
