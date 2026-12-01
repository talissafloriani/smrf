#!/usr/bin/env Rscript

.libPaths(c("~/smrf_project/Rlibs", .libPaths()))

suppressPackageStartupMessages({
  library(rrBLUP)
})

project_root <- path.expand("~/smrf_project")

geno_file <- file.path(
  project_root,
  "cassava_project/data/cassava_Iragaba_rare_MAF005_05_hapmap_iupac.txt"
)

out_dir <- file.path(project_root, "cassava_project/data")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("Reading HapMap genotype:\n")
cat(geno_file, "\n")

geno <- read.table(
  geno_file,
  sep = "\t",
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  quote = "",
  comment.char = ""
)

cat("Dimensions:\n")
print(dim(geno))

sample_ids <- colnames(geno)[12:ncol(geno)]

writeLines(
  sample_ids,
  file.path(out_dir, "cassava_sample_ids.txt")
)

marker_map <- data.frame(
  marker = geno$rs,
  chr = geno$chrom,
  pos = geno$pos,
  alleles = geno$alleles,
  stringsAsFactors = FALSE
)

write.csv(
  marker_map,
  file.path(out_dir, "cassava_marker_map_raw.csv"),
  row.names = FALSE
)

iupac_to_numeric <- function(g, alleles) {
  alle <- strsplit(alleles, "/", fixed = TRUE)[[1]]
  a1 <- alle[1]
  a2 <- alle[2]
  
  pair <- paste(sort(c(a1, a2)), collapse = "")
  
  het <- switch(
    pair,
    "AG" = "R",
    "CT" = "Y",
    "CG" = "S",
    "AT" = "W",
    "GT" = "K",
    "AC" = "M",
    "N"
  )
  
  x <- rep(NA_real_, length(g))
  x[g == a1] <- -1
  x[g == a2] <- 1
  x[g == het] <- 0
  x[g %in% c("N", "NA", "-", "")] <- NA_real_
  x
}

cat("Converting genotype matrix to numeric additive coding...\n")

Gchar <- as.matrix(geno[, 12:ncol(geno)])

X <- matrix(
  NA_real_,
  nrow = ncol(Gchar),
  ncol = nrow(Gchar)
)

rownames(X) <- sample_ids
colnames(X) <- geno$rs

for (j in seq_len(nrow(Gchar))) {
  X[, j] <- iupac_to_numeric(Gchar[j, ], geno$alleles[j])
  if (j %% 5000 == 0) cat("Processed", j, "markers\n")
}

cat("Numeric matrix dimensions:\n")
print(dim(X))

missing_rate <- colMeans(is.na(X))
is_variable <- apply(X, 2, function(z) length(unique(z[!is.na(z)])) > 1)

X_tmp <- X

for (j in seq_len(ncol(X_tmp))) {
  if (anyNA(X_tmp[, j])) {
    X_tmp[is.na(X_tmp[, j]), j] <- mean(X_tmp[, j], na.rm = TRUE)
  }
}

p <- colMeans((X_tmp + 1) / 2, na.rm = TRUE)
maf <- pmin(p, 1 - p)

keep <- is_variable & missing_rate <= 0.50 & maf >= 0.005 & maf <= 0.05

cat("Markers before filter:", ncol(X), "\n")
cat("Markers after filter:", sum(keep), "\n")

X_filt <- X[, keep, drop = FALSE]
marker_map_filt <- marker_map[keep, , drop = FALSE]

saveRDS(
  X_filt,
  file.path(out_dir, "cassava_genotype_numeric_additive_filtered_for_K.rds")
)

write.csv(
  marker_map_filt,
  file.path(out_dir, "cassava_marker_map_filtered_for_K.csv"),
  row.names = FALSE
)

cat("Computing K with rrBLUP::A.mat...\n")

K <- rrBLUP::A.mat(
  X_filt,
  min.MAF = NULL,
  max.missing = NULL,
  impute.method = "mean",
  return.imputed = FALSE
)

saveRDS(K, file.path(out_dir, "cassava_K.rds"))

write.table(
  K,
  file.path(out_dir, "cassava_K.rel"),
  sep = "\t",
  quote = FALSE,
  col.names = NA
)

cat("Done.\n")
cat("K dimensions:\n")
print(dim(K))

cat("K diagonal summary:\n")
print(summary(diag(K)))

cat("Symmetry check:\n")
print(max(abs(K - t(K))))

cat("Minimum eigenvalue:\n")
print(min(eigen(K, symmetric = TRUE, only.values = TRUE)$values))
