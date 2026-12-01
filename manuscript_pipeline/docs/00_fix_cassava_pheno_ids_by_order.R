#!/usr/bin/env Rscript

project_root <- path.expand("~/smrf_project")

sample_file <- file.path(
  project_root,
  "cassava_project/data/cassava_sample_ids.txt"
)

sample_ids <- readLines(sample_file)

scenarios <- c(
  "cassava_strong_additive",
  "cassava_weak_additive",
  "cassava_strong_dominance",
  "cassava_weak_dominance",
  "cassava_epistasis"
)

for (sc in scenarios) {
  sc_dir <- file.path(project_root, "cassava_project/simulation", sc)
  
  pheno_files <- list.files(
    sc_dir,
    pattern = "^Simulated_Data_Rep[0-9]+_Herit_.*\\.txt$",
    full.names = TRUE
  )
  
  cat("\n==============================\n")
  cat("Scenario:", sc, "\n")
  cat("Phenotype files:", length(pheno_files), "\n")
  
  if (length(pheno_files) == 0) {
    warning("No phenotype files found for ", sc)
    next
  }
  
  for (f in pheno_files) {
    pheno <- read.table(
      f,
      header = TRUE,
      sep = "",
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
    
    if (nrow(pheno) != length(sample_ids)) {
      stop(
        "Row mismatch in ", f,
        ": pheno rows = ", nrow(pheno),
        ", sample IDs = ", length(sample_ids)
      )
    }
    
    backup <- paste0(f, ".before_id_fix")
    
    if (!file.exists(backup)) {
      file.copy(f, backup)
    }
    
    pheno[[1]] <- sample_ids
    
    write.table(
      pheno,
      file = f,
      sep = "\t",
      quote = FALSE,
      row.names = FALSE,
      col.names = TRUE
    )
  }
  
  cat("Fixed IDs for scenario:", sc, "\n")
}

cat("\nAll cassava phenotype IDs fixed by sample order.\n")
