#!/usr/bin/env Rscript

# Prepare GEMMA phenotype files for epistasis scenario
# Input: .fam-like file with 100 phenotype columns in columns 6:105
# Output: one .phen file per replicate, in FAM order

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 1) {
  stop("Usage: Rscript prepare_gemma_pheno_epistasis.R <wide_pheno_file>")
}

wide_pheno_file <- args[1]

plink_fam <- "gemma_runs/epistasis/plink/Ames_panel.fam"
out_dir <- "gemma_runs/epistasis/pheno"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(wide_pheno_file)) {
  stop("Wide phenotype file not found: ", wide_pheno_file)
}

if (!file.exists(plink_fam)) {
  stop("FAM file not found: ", plink_fam)
}

fam <- read.table(
  plink_fam,
  header = FALSE,
  stringsAsFactors = FALSE
)

fam_iid <- as.character(fam[[2]])

cat("Number of individuals in FAM:", length(fam_iid), "\n")

ph <- read.table(
  wide_pheno_file,
  header = FALSE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

cat("Wide phenotype dimensions:\n")
print(dim(ph))

cat("First rows:\n")
print(head(ph[, 1:min(8, ncol(ph))]))

# In .fam-like file:
# column 1 = FID
# column 2 = IID
# columns 3-5 = pedigree/sex-like fields
# columns 6:105 = 100 phenotype replicates

pheno_iid <- as.character(ph[[2]])

overlap <- sum(fam_iid %in% pheno_iid)

cat("Overlap between PLINK FAM IID and wide phenotype IID:", overlap, "\n")

if (overlap == 0) {
  stop("No overlap between FAM IDs and phenotype IDs.")
}

idx <- match(fam_iid, pheno_iid)

if (any(is.na(idx))) {
  missing_ids <- fam_iid[is.na(idx)]
  cat("First missing IDs:\n")
  print(head(missing_ids, 20))
  stop("Some FAM IDs were not found in phenotype file.")
}

pheno_cols <- 6:ncol(ph)

cat("Number of phenotype columns detected:", length(pheno_cols), "\n")

if (length(pheno_cols) != 100) {
  warning("Expected 100 phenotype columns, but found ", length(pheno_cols))
}

for (i in seq_along(pheno_cols)) {
  
  col_index <- pheno_cols[i]
  y <- as.numeric(ph[[col_index]])
  y_ordered <- y[idx]
  
  if (any(is.na(y_ordered))) {
    stop("Missing phenotype values after ordering for phenotype column index: ", col_index)
  }
  
  out_file <- file.path(out_dir, sprintf("rep_%03d.phen", i))
  
  write.table(
    y_ordered,
    file = out_file,
    row.names = FALSE,
    col.names = FALSE,
    quote = FALSE,
    sep = "\t"
  )
  
  cat("Saved:", out_file, " from wide file column: ", col_index, "\n")
}

cat("Done preparing epistasis GEMMA phenotype files.\n")
