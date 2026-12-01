#!/bin/bash
#SBATCH --job-name=cassava_MAF005plus_K
#SBATCH --partition=secondary
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=96G
#SBATCH --output=/u/talissa2/smrf_project/logs/cassava_MAF005plus_K_%j.out
#SBATCH --error=/u/talissa2/smrf_project/logs/cassava_MAF005plus_K_%j.err

set -euo pipefail

cd /u/talissa2/smrf_project

Rscript - <<'RSCRIPT'
.libPaths(c("~/smrf_project/Rlibs", .libPaths()))

library(data.table)
library(rrBLUP)

root <- "/u/talissa2/smrf_project"

traw_file <- file.path(root, "cassava_project/data/MAF005plus/cassava_Iragaba_MAF005plus_missing50.traw")
fam_file <- file.path(root, "gemma_runs/cassava/plink_MAF005plus/cassava_Iragaba_MAF005plus_missing50.fam")

outdir <- file.path(root, "cassava_project/data/MAF005plus")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

cat("Reading TRAW:\n", traw_file, "\n")
traw <- fread(traw_file)

cat("TRAW dim:\n")
print(dim(traw))

cat("TRAW first 12 columns:\n")
print(colnames(traw)[1:min(12, ncol(traw))])

sample_ids <- read.table(fam_file, stringsAsFactors = FALSE)$V2

## PLINK2 .traw format:
## CHR SNP CM POS COUNTED ALT sample1 sample2 ...
sample_cols <- colnames(traw)[7:ncol(traw)]

cat("N samples from FAM:", length(sample_ids), "\n")
cat("N sample columns in TRAW:", length(sample_cols), "\n")

if (length(sample_cols) != length(sample_ids)) {
  stop("Sample column count does not match FAM sample count.")
}

G <- as.matrix(traw[, ..sample_cols])
storage.mode(G) <- "numeric"

## G is markers x samples, dosage 0/1/2.
## Convert to SMRF matrix X: samples x markers, coded -1/0/1.
X <- t(G - 1)

rownames(X) <- sample_ids
colnames(X) <- traw$SNP

## IMPORTANT:
## MAF is marker-level, so calculate across samples for each marker.
maf <- rowMeans(G, na.rm = TRUE) / 2
maf <- pmin(maf, 1 - maf)

missing_rate <- rowMeans(is.na(G))

map <- data.frame(
  marker = traw$SNP,
  chr = traw$CHR,
  pos = traw$POS,
  maf = maf,
  missing_rate = missing_rate,
  stringsAsFactors = FALSE
)

cat("X dim:\n")
print(dim(X))

cat("Map dim:\n")
print(dim(map))

cat("MAF summary:\n")
print(summary(maf))

cat("Missing summary:\n")
print(summary(missing_rate))

cat("Markers MAF >= 0.005:", sum(maf >= 0.005, na.rm = TRUE), "\n")
cat("Markers MAF >= 0.05:", sum(maf >= 0.05, na.rm = TRUE), "\n")
cat("Markers 0.005 <= MAF < 0.05:", sum(maf >= 0.005 & maf < 0.05, na.rm = TRUE), "\n")

saveRDS(X, file.path(outdir, "cassava_genotype_numeric_additive_MAF005plus.rds"))
write.csv(map, file.path(outdir, "cassava_marker_map_MAF005plus.csv"), row.names = FALSE)
writeLines(sample_ids, file.path(outdir, "cassava_sample_ids_MAF005plus.txt"))

cat("Building K with rrBLUP::A.mat...\n")
K <- rrBLUP::A.mat(X, impute.method = "mean", return.imputed = FALSE)

rownames(K) <- sample_ids
colnames(K) <- sample_ids

saveRDS(K, file.path(outdir, "cassava_K_MAF005plus.rds"))
write.table(K, file.path(outdir, "cassava_K_MAF005plus.rel"), quote = FALSE, row.names = TRUE, col.names = TRUE)

cat("Written files:\n")
print(list.files(outdir, full.names = TRUE))

cat("Done.\n")
RSCRIPT
