ids <- readRDS("precomputed/sample_ids_geno.rds")

pheno_dir <- "simulation/new_scenarios/scenario_weak_dominance"

files <- Sys.glob(file.path(pheno_dir, "Simulated_Data_Rep*_Herit_0.1.txt"))

if (length(files) == 0) {
  stop("No weak dominance phenotype files found")
}

cat("Number of phenotype files found:", length(files), "\n")
cat("First files:\n")
print(head(files))

for (f in files) {
  ph <- read.table(f, header = TRUE, sep = "\t", stringsAsFactors = FALSE)

  if (nrow(ph) != length(ids)) {
    stop(sprintf("Row mismatch in %s: pheno=%d, ids=%d", f, nrow(ph), length(ids)))
  }

  # Keep phenotype/trait columns unchanged.
  # Replace first column with true genotype sample IDs.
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

cat("All weak dominance phenotype files updated.\n")
