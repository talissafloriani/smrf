#!/usr/bin/env Rscript

## ============================================================
## 00_make_sorghum_K_from_hapmap.R
## Create sorghum genomic relationship matrix from HapMap
## ============================================================

.libPaths(c("~/smrf_project/Rlibs", .libPaths()))

suppressPackageStartupMessages({
  library(data.table)
  library(rrBLUP)
})

project_root <- path.expand("~/smrf_project")

geno_file <- file.path(
  project_root,
  "sorghum_project/data/markers_sorghum_panel.txt"
)

out_dir <- file.path(project_root, "sorghum_project/data")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

cat("===== INPUT =====\n")
cat("Genotype file:", geno_file, "\n")

if (!file.exists(geno_file)) {
  stop("Genotype file not found: ", geno_file)
}

## ============================================================
## Read HapMap
## ============================================================

cat("\n===== READING HAPMAP =====\n")
hm <- fread(geno_file, data.table = FALSE, check.names = FALSE)

cat("HapMap dimensions:\n")
print(dim(hm))

## HapMap metadata columns
first_geno_col <- 12
geno_cols <- first_geno_col:ncol(hm)

sample_ids <- colnames(hm)[geno_cols]

cat("Number of SNPs:", nrow(hm), "\n")
cat("Number of samples:", length(sample_ids), "\n")

writeLines(
  sample_ids,
  con = file.path(out_dir, "sorghum_sample_ids.txt")
)

## ============================================================
## Marker map
## ============================================================

marker_map <- data.frame(
  marker = hm[["rs#"]],
  alleles = hm[["alleles"]],
  chr = hm[["chrom"]],
  pos = hm[["pos"]],
  stringsAsFactors = FALSE
)

write.csv(
  marker_map,
  file.path(out_dir, "sorghum_marker_map_raw.csv"),
  row.names = FALSE
)

## ============================================================
## Convert HapMap A/C/G/T/N to numeric additive matrix
## Rows = individuals
## Columns = SNPs
##
## allele 1 = -1
## allele 2 =  1
## missing  = NA
## ============================================================

cat("\n===== CONVERTING GENOTYPES =====\n")

G_raw <- as.matrix(hm[, geno_cols])
storage.mode(G_raw) <- "character"

allele_split <- strsplit(hm[["alleles"]], "/", fixed = TRUE)
allele1 <- vapply(allele_split, function(x) x[1], character(1))
allele2 <- vapply(allele_split, function(x) x[2], character(1))

n_snp <- nrow(G_raw)
n_ind <- ncol(G_raw)

## Create matrix individuals x SNPs
X <- matrix(NA_real_, nrow = n_ind, ncol = n_snp)
rownames(X) <- sample_ids
colnames(X) <- hm[["rs#"]]

for (j in seq_len(n_snp)) {
  g <- G_raw[j, ]
  
  xj <- rep(NA_real_, length(g))
  xj[g == allele1[j]] <- -1
  xj[g == allele2[j]] <-  1
  
  ## Treat common missing/problem codes as NA
  xj[g %in% c("N", "NN", "", "-", "--", "NA", "nan", "NaN")] <- NA_real_
  
  X[, j] <- xj
  
  if (j %% 10000 == 0) {
    cat("Converted SNP", j, "of", n_snp, "\n")
  }
}

cat("Finished conversion.\n")
cat("Numeric genotype dimensions:\n")
print(dim(X))

## ============================================================
## Filter markers
## ============================================================

cat("\n===== FILTERING MARKERS =====\n")

missing_rate <- colMeans(is.na(X))

allele_mean <- colMeans(X, na.rm = TRUE)
is_poly <- apply(X, 2, function(z) length(unique(z[!is.na(z)])) > 1)

keep <- missing_rate <= 0.20 & is_poly & !is.na(allele_mean)

cat("Markers before filtering:", ncol(X), "\n")
cat("Markers after filtering:", sum(keep), "\n")
cat("Markers removed:", sum(!keep), "\n")

X_filt <- X[, keep, drop = FALSE]
marker_map_filt <- marker_map[keep, ]

write.csv(
  marker_map_filt,
  file.path(out_dir, "sorghum_marker_map_filtered_for_K.csv"),
  row.names = FALSE
)

saveRDS(
  X_filt,
  file.path(out_dir, "sorghum_genotype_numeric_additive_filtered_for_K.rds")
)

## ============================================================
## Create genomic relationship matrix
## ============================================================

cat("\n===== COMPUTING K WITH rrBLUP::A.mat =====\n")

K <- A.mat(
  X_filt,
  min.MAF = NULL,
  max.missing = NULL,
  impute.method = "mean",
  return.imputed = FALSE
)

cat("K dimensions:\n")
print(dim(K))

## Force row/col names
rownames(K) <- sample_ids
colnames(K) <- sample_ids

## Symmetry check
sym_diff <- max(abs(K - t(K)), na.rm = TRUE)
cat("Max symmetry difference:", sym_diff, "\n")

## Diagonal summary
cat("K diagonal summary:\n")
print(summary(diag(K)))

## Eigenvalue quick check
eig_min <- min(eigen(K, symmetric = TRUE, only.values = TRUE)$values)
cat("Minimum eigenvalue:", eig_min, "\n")

## Save outputs
saveRDS(
  K,
  file.path(out_dir, "sorghum_K.rds")
)

write.table(
  K,
  file.path(out_dir, "sorghum_K.rel"),
  sep = "\t",
  quote = FALSE,
  col.names = NA
)

cat("\n===== SAVED FILES =====\n")
cat(file.path(out_dir, "sorghum_K.rds"), "\n")
cat(file.path(out_dir, "sorghum_K.rel"), "\n")
cat(file.path(out_dir, "sorghum_genotype_numeric_additive_filtered_for_K.rds"), "\n")
cat(file.path(out_dir, "sorghum_marker_map_filtered_for_K.csv"), "\n")
cat(file.path(out_dir, "sorghum_sample_ids.txt"), "\n")

cat("\nDone creating sorghum K.\n")
