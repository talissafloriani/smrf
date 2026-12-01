#!/usr/bin/env Rscript

wide_file <- "gemma_runs/scenario_rare_additive/gemma_docs/Simulated_Data_100_Reps_Herit_0.3.fam"
out_dir <- "gemma_runs/scenario_rare_additive/pheno"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(wide_file)) {
  stop("File not found: ", wide_file)
}

# This file has no header:
# col1 = FID
# col2 = IID
# col3 = father
# col4 = mother
# col5 = sex
# col6 onward = phenotype reps
dat <- read.table(
  wide_file,
  header = FALSE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

cat("Dimensions of wide phenotype file:\n")
print(dim(dat))

n_ind <- nrow(dat)
n_cols <- ncol(dat)

cat("Individuals:", n_ind, "\n")
cat("Columns:", n_cols, "\n")

if (n_cols < 105) {
  warning("Expected at least 105 columns: 5 FAM columns + 100 phenotypes.")
}

# phenotype columns are 6 to 105
pheno_cols <- 6:min(105, n_cols)

cat("Number of phenotype columns used:", length(pheno_cols), "\n")
cat("Phenotype columns used:", min(pheno_cols), "to", max(pheno_cols), "\n")

for (i in seq_along(pheno_cols)) {
  col_idx <- pheno_cols[i]
  y <- as.numeric(dat[[col_idx]])
  
  if (any(is.na(y))) {
    stop("NA values found in phenotype column ", col_idx, " for replicate ", i)
  }
  
  out_file <- file.path(out_dir, sprintf("rep_%03d.phen", i))
  
  write.table(
    y,
    file = out_file,
    row.names = FALSE,
    col.names = FALSE,
    quote = FALSE,
    sep = "\t"
  )
  
  cat("Saved:", out_file, "from column", col_idx, "\n")
}

cat("Done preparing rare additive GEMMA phenotype files.\n")
