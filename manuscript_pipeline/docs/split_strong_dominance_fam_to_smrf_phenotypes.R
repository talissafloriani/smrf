#!/usr/bin/env Rscript

wide_file <- "simulation/new_scenarios/scenario_strong_dominance/Simulated_Data_100_Reps_Herit_0.99.fam"
out_dir <- "simulation/new_scenarios/scenario_strong_dominance/Phenotypes_split"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

ids <- readRDS("precomputed/sample_ids_geno.rds")

dat <- read.table(
  wide_file,
  header = FALSE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

cat("Wide phenotype file dimensions:\n")
print(dim(dat))

if (nrow(dat) != length(ids)) {
  stop("Row mismatch: wide file has ", nrow(dat), " rows, genotype IDs have ", length(ids))
}

# FAM-like file:
# V1 = FID
# V2 = IID
# V3 = father
# V4 = mother
# V5 = sex
# V6 onward = phenotype replicates
pheno_cols <- 6:ncol(dat)

if (length(pheno_cols) > 100) {
  pheno_cols <- pheno_cols[1:100]
}

cat("Number of phenotype columns used:", length(pheno_cols), "\n")
cat("Phenotype columns:", min(pheno_cols), "to", max(pheno_cols), "\n")

for (i in seq_along(pheno_cols)) {
  y <- as.numeric(dat[[pheno_cols[i]]])
  
  if (any(is.na(y))) {
    stop("NA values in phenotype column ", pheno_cols[i], " for rep ", i)
  }
  
  out <- data.frame(
    X.Trait. = ids,
    trait = y
  )
  
  out_file <- file.path(
    out_dir,
    sprintf("Simulated_Data_Rep%d_Herit_0.99.txt", i)
  )
  
  write.table(
    out,
    file = out_file,
    sep = "\t",
    row.names = FALSE,
    col.names = TRUE,
    quote = FALSE
  )
  
  cat("Saved:", out_file, "\n")
}

cat("Done splitting strong dominance phenotypes for SMRF.\n")

