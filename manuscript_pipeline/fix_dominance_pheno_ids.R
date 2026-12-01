ids <- readRDS("precomputed/sample_ids_geno.rds")

pheno_dir <- "MRF_scripts_complete/simulation/dominance_scenario_AMES_panel"

files <- Sys.glob(file.path(pheno_dir, "Simulated_Data_Rep*_Herit_0.99.txt"))

if (length(files) == 0) {
  stop("No dominance phenotype files found")
}

for (f in files) {
  ph <- read.table(f, header = TRUE, sep = "\t", stringsAsFactors = FALSE)

  if (nrow(ph) != length(ids)) {
    stop(sprintf("Row mismatch in %s: pheno=%d, ids=%d", f, nrow(ph), length(ids)))
  }

  # keep second column as trait, replace first column with true sample IDs
  ph[[1]] <- ids

  write.table(
    ph,
    file = f,
    sep = "\t",
    row.names = FALSE,
    col.names = TRUE,
    quote = FALSE
  )

  cat("Fixed:", f, "\n")
}

cat("All dominance phenotype files updated.\n")
