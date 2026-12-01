## ============================================================
## Check raw maize Ames panel MAF distribution
## Input: Ames_Data/Ames_panel.hmp.txt
## Handles HapMap genotype calls including homozygotes, heterozygotes, N/missing
## ============================================================

root <- "/u/talissa2/smrf_project"

hapmap_file <- file.path(root, "Ames_Data/Ames_panel.hmp.txt")
outdir <- file.path(root, "Ames_Data/maf_summary")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

cat("Reading HapMap:\n", hapmap_file, "\n")

hm <- read.table(
  hapmap_file,
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE,
  quote = "",
  comment.char = ""
)

cat("HapMap dimensions:\n")
print(dim(hm))

metadata_cols <- c(
  "rs#", "alleles", "chrom", "pos", "strand", "assembly#",
  "center", "protLSID", "assayLSID", "panelLSID", "QCcode"
)

geno_cols <- setdiff(colnames(hm), metadata_cols)

cat("Number of markers:", nrow(hm), "\n")
cat("Number of genotype columns:", length(geno_cols), "\n")

iupac_to_alleles <- list(
  A = c("A", "A"),
  C = c("C", "C"),
  G = c("G", "G"),
  T = c("T", "T"),
  R = c("A", "G"),
  Y = c("C", "T"),
  S = c("G", "C"),
  W = c("A", "T"),
  K = c("G", "T"),
  M = c("A", "C")
)

calc_marker_maf <- function(calls, allele_string) {
  calls <- toupper(as.character(calls))
  calls[calls %in% c("N", "NN", "-", "?", ".", "", "NA")] <- NA

  alleles_ref <- unlist(strsplit(allele_string, "/", fixed = TRUE))
  alleles_ref <- toupper(alleles_ref)
  alleles_ref <- alleles_ref[alleles_ref %in% c("A", "C", "G", "T")]

  allele_counts <- setNames(c(A = 0, C = 0, G = 0, T = 0), c("A", "C", "G", "T"))
  n_called <- 0L
  n_het <- 0L
  n_missing <- sum(is.na(calls))

  for (x in calls[!is.na(calls)]) {
    if (x %in% names(iupac_to_alleles)) {
      aa <- iupac_to_alleles[[x]]
      allele_counts[aa[1]] <- allele_counts[aa[1]] + 1
      allele_counts[aa[2]] <- allele_counts[aa[2]] + 1
      n_called <- n_called + 1L
      if (aa[1] != aa[2]) n_het <- n_het + 1L
    }
  }

  total_alleles <- sum(allele_counts)

  if (total_alleles == 0) {
    return(c(
      maf = NA_real_,
      minor_allele = NA,
      major_allele = NA,
      n_called = n_called,
      n_missing = n_missing,
      missing_rate = n_missing / length(calls),
      n_het = n_het,
      het_rate = NA_real_
    ))
  }

  freqs <- allele_counts / total_alleles
  present <- freqs[freqs > 0]

  if (length(present) < 2) {
    maf <- 0
    minor <- names(present)[1]
    major <- names(present)[1]
  } else {
    maf <- min(present)
    minor <- names(which.min(present))
    major <- names(which.max(present))
  }

  c(
    maf = as.numeric(maf),
    minor_allele = minor,
    major_allele = major,
    n_called = n_called,
    n_missing = n_missing,
    missing_rate = n_missing / length(calls),
    n_het = n_het,
    het_rate = ifelse(n_called > 0, n_het / n_called, NA_real_)
  )
}

cat("Calculating MAF marker-by-marker...\n")

res_list <- vector("list", nrow(hm))

for (i in seq_len(nrow(hm))) {
  if (i %% 50000 == 0) cat("Processed", i, "markers\n")

  stats <- calc_marker_maf(
    calls = unlist(hm[i, geno_cols, drop = TRUE], use.names = FALSE),
    allele_string = hm$alleles[i]
  )

  res_list[[i]] <- data.frame(
    marker = hm[["rs#"]][i],
    chr = hm[["chrom"]][i],
    pos = hm[["pos"]][i],
    alleles = hm[["alleles"]][i],
    maf = as.numeric(stats["maf"]),
    minor_allele = as.character(stats["minor_allele"]),
    major_allele = as.character(stats["major_allele"]),
    n_called = as.integer(as.numeric(stats["n_called"])),
    n_missing = as.integer(as.numeric(stats["n_missing"])),
    missing_rate = as.numeric(stats["missing_rate"]),
    n_het = as.integer(as.numeric(stats["n_het"])),
    het_rate = as.numeric(stats["het_rate"]),
    stringsAsFactors = FALSE
  )
}

maf_df <- do.call(rbind, res_list)

out_file <- file.path(outdir, "Ames_panel_raw_maf_distribution.csv")
write.csv(maf_df, out_file, row.names = FALSE)

cat("\nMAF summary:\n")
print(summary(maf_df$maf))

cat("\nMissing-rate summary:\n")
print(summary(maf_df$missing_rate))

cat("\nHeterozygosity-rate summary:\n")
print(summary(maf_df$het_rate))

bins <- data.frame(
  category = c(
    "monomorphic_or_MAF0",
    "ultra_rare_0_0.001",
    "rare_0.001_0.005",
    "rare_0.005_0.01",
    "lowfreq_0.01_0.05",
    "common_0.05_0.50"
  ),
  n_markers = c(
    sum(!is.na(maf_df$maf) & maf_df$maf == 0),
    sum(!is.na(maf_df$maf) & maf_df$maf > 0 & maf_df$maf < 0.001),
    sum(!is.na(maf_df$maf) & maf_df$maf >= 0.001 & maf_df$maf < 0.005),
    sum(!is.na(maf_df$maf) & maf_df$maf >= 0.005 & maf_df$maf < 0.01),
    sum(!is.na(maf_df$maf) & maf_df$maf >= 0.01 & maf_df$maf < 0.05),
    sum(!is.na(maf_df$maf) & maf_df$maf >= 0.05 & maf_df$maf <= 0.50)
  )
)

bins$percent <- 100 * bins$n_markers / sum(bins$n_markers)

cat("\nMAF bins:\n")
print(bins)

bins_file <- file.path(outdir, "Ames_panel_raw_maf_bins.csv")
write.csv(bins, bins_file, row.names = FALSE)

cat("\nWritten:\n")
cat(out_file, "\n")
cat(bins_file, "\n")

cat("\nCounts under common filtering thresholds:\n")
cat("MAF >= 0.0001:", sum(maf_df$maf >= 0.0001, na.rm = TRUE), "\n")
cat("MAF >= 0.0004:", sum(maf_df$maf >= 0.0004, na.rm = TRUE), "\n")
cat("MAF >= 0.001 :", sum(maf_df$maf >= 0.001, na.rm = TRUE), "\n")
cat("MAF >= 0.005 :", sum(maf_df$maf >= 0.005, na.rm = TRUE), "\n")
cat("MAF >= 0.01  :", sum(maf_df$maf >= 0.01, na.rm = TRUE), "\n")
cat("MAF >= 0.05  :", sum(maf_df$maf >= 0.05, na.rm = TRUE), "\n")

cat("\nRare-panel counts:\n")
cat("0.005 <= MAF <= 0.05:", sum(maf_df$maf >= 0.005 & maf_df$maf <= 0.05, na.rm = TRUE), "\n")
cat("0.008 <= MAF <= 0.04:", sum(maf_df$maf >= 0.008 & maf_df$maf <= 0.04, na.rm = TRUE), "\n")
cat("0.01  <= MAF <= 0.05:", sum(maf_df$maf >= 0.01  & maf_df$maf <= 0.05, na.rm = TRUE), "\n")
