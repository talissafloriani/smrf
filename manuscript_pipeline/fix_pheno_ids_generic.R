#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 1) {
  stop("Usage: Rscript fix_pheno_ids_generic.R <scenario_dir>")
}

scenario_dir <- args[1]

ids <- readRDS("precomputed/sample_ids_geno.rds")

files <- c(
  Sys.glob(file.path(scenario_dir, "Simulated_Data_Rep*_Herit_*.txt")),
  Sys.glob(file.path(scenario_dir, "Simulated_Data__Rep*_Herit_*.txt"))
)

files <- unique(files)

if (length(files) == 0) {
  stop("No phenotype files found in: ", scenario_dir)
}

cat("Scenario dir:", scenario_dir, "\n")
cat("Number of phenotype files found:", length(files), "\n")
print(head(files))

for (f in files) {
  ph <- read.table(
    f,
    header = TRUE,
    sep = "\t",
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  
  if (nrow(ph) != length(ids)) {
    stop(sprintf(
      "Row mismatch in %s: pheno=%d, ids=%d",
      f, nrow(ph), length(ids)
    ))
  }
  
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

cat("All phenotype files updated for:", scenario_dir, "\n")
