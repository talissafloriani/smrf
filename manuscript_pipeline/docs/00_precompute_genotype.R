#!/usr/bin/env Rscript

user_lib <- "~/smrf_project/Rlibs"
if (dir.exists(path.expand(user_lib))) {
  .libPaths(c(path.expand(user_lib), .libPaths()))
}

suppressPackageStartupMessages({
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)

project_root <- if (length(args) >= 1) args[1] else getwd()
project_root <- normalizePath(project_root, winslash = "/", mustWork = FALSE)

cat("Project root:", project_root, "\n")

genotype_file <- file.path(project_root, "Ames_Data", "Ames_panel.hmp.txt")
precomputed_dir <- file.path(project_root, "precomputed")

dir.create(precomputed_dir, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(genotype_file)) {
  stop("Genotype file not found: ", genotype_file)
}

norm_ids <- function(x) {
  x <- as.character(x)
  x <- gsub('[\r\n"]', "", x)
  x <- trimws(x)
  x <- gsub(":", ".", x)
  x
}

iupac_het <- list(
  R = c("A","G"),
  Y = c("C","T"),
  S = c("G","C"),
  W = c("A","T"),
  K = c("G","T"),
  M = c("A","C")
)

infer_alleles_from_calls <- function(colj) {
  colj <- toupper(trimws(as.character(colj)))
  colj[colj %in% c("", "N", "NA", ".", "-", "--")] <- NA_character_

  nuc <- colj[colj %in% c("A","C","G","T")]
  if (length(nuc) == 0) return(c(NA_character_, NA_character_))

  tab <- sort(table(nuc), decreasing = TRUE)
  alle <- names(tab)

  if (length(alle) < 2) return(c(NA_character_, NA_character_))
  c(alle[1], alle[2])
}

convert_hapmap_calls_to_101 <- function(X_all_raw) {
  missing_codes <- c("", "N", "NN", "NA", ".", "./.", "-", "--")

  n_samples <- nrow(X_all_raw)
  n_snps    <- ncol(X_all_raw)
  X <- matrix(NA_integer_, n_samples, n_snps)

  for (j in seq_len(n_snps)) {
    if (j %% 50000 == 0) {
      cat("Converted SNP", j, "of", n_snps, "\n")
      flush.console()
    }

    colj <- toupper(trimws(as.character(X_all_raw[, j])))
    colj[colj %in% missing_codes] <- NA_character_

    alle2 <- infer_alleles_from_calls(colj)
    a1 <- alle2[1]
    a2 <- alle2[2]
    if (is.na(a1) || is.na(a2)) next

    xj <- rep(NA_integer_, length(colj))
    xj[colj == a1] <-  1L
    xj[colj == a2] <- -1L

    for (code in names(iupac_het)) {
      if (setequal(iupac_het[[code]], c(a1, a2))) {
        xj[colj == code] <- 0L
      }
    }

    X[, j] <- xj
  }

  X
}

cat("Reading genotype table...\n")
geno <- fread(genotype_file, header = TRUE)

meta_cols <- match("QCcode", names(geno))
if (is.na(meta_cols)) {
  stop("Could not find 'QCcode' in HapMap header")
}

snp_col   <- "rs#"
chrom_col <- "chrom"

if (!(snp_col %in% names(geno))) stop("Missing SNP column: ", snp_col)
if (!(chrom_col %in% names(geno))) stop("Missing chromosome column: ", chrom_col)

sample_ids <- colnames(geno)[(meta_cols + 1):ncol(geno)]

cat("Building raw genotype matrix...\n")
individuals_data <- as.matrix(geno[, lapply(.SD, as.character), .SDcols = sample_ids])
X_all_raw <- t(individuals_data)
rownames(X_all_raw) <- norm_ids(sample_ids)

cat("Creating SNP IDs and chromosome map...\n")
snp_ids <- make.names(geno[[snp_col]], unique = TRUE)
snp_chr_map <- setNames(geno[[chrom_col]], snp_ids)

cat("Converting HapMap calls...\n")
X_all <- convert_hapmap_calls_to_101(X_all_raw)
rownames(X_all) <- rownames(X_all_raw)
colnames(X_all) <- snp_ids

cat("Saving precomputed files...\n")
saveRDS(X_all, file.path(precomputed_dir, "X_all.rds"))
saveRDS(snp_chr_map, file.path(precomputed_dir, "snp_chr_map.rds"))
saveRDS(rownames(X_all), file.path(precomputed_dir, "sample_ids_geno.rds"))

cat("Finished successfully.\n")
cat("Saved:\n")
cat(" -", file.path(precomputed_dir, "X_all.rds"), "\n")
cat(" -", file.path(precomputed_dir, "snp_chr_map.rds"), "\n")
cat(" -", file.path(precomputed_dir, "sample_ids_geno.rds"), "\n")
