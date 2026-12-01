#!/bin/bash
#SBATCH --job-name=maize_raw_maf
#SBATCH --partition=secondary
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --output=/u/talissa2/smrf_project/logs/maize_raw_maf_%j.out
#SBATCH --error=/u/talissa2/smrf_project/logs/maize_raw_maf_%j.err

cd /u/talissa2/smrf_project

module load plink2/2.0.0a.6.9

OUTDIR="Ames_Data/maf_summary"
mkdir -p "$OUTDIR"

BFILE="simulation/new_scenarios/scenario_weak_additive/Ames_panel"

echo "Using BFILE: $BFILE"
echo "Started: $(date)"

plink2 \
  --bfile "$BFILE" \
  --allow-extra-chr \
  --freq \
  --missing variant-only \
  --out "$OUTDIR/Ames_panel_raw"

echo "Summarizing MAF..."

Rscript - <<'RSCRIPT'
outdir <- "Ames_Data/maf_summary"

afreq_file <- file.path(outdir, "Ames_panel_raw.afreq")
vmiss_file <- file.path(outdir, "Ames_panel_raw.vmiss")

af <- read.table(afreq_file, header = TRUE, stringsAsFactors = FALSE)
miss <- read.table(vmiss_file, header = TRUE, stringsAsFactors = FALSE)

cat("AFREQ columns:\n")
print(colnames(af))

cat("VMISS columns:\n")
print(colnames(miss))

## PLINK2 usually gives ALT_FREQS. MAF is min(ALT_FREQS, 1 - ALT_FREQS)
freq_col <- intersect(c("ALT_FREQS", "ALT_FREQ"), colnames(af))[1]
if (is.na(freq_col)) stop("Could not find ALT frequency column in afreq.")

af$alt_freq <- as.numeric(af[[freq_col]])
af$maf <- pmin(af$alt_freq, 1 - af$alt_freq)

## Missing column can be F_MISS
miss_col <- intersect(c("F_MISS", "F_MISSING"), colnames(miss))[1]
if (!is.na(miss_col)) {
  miss_sub <- miss[, c("ID", miss_col)]
  colnames(miss_sub) <- c("ID", "missing_rate")
  af <- merge(af, miss_sub, by = "ID", all.x = TRUE)
} else {
  af$missing_rate <- NA_real_
}

summary_file <- file.path(outdir, "Ames_panel_raw_maf_distribution_from_plink.csv")
write.csv(af, summary_file, row.names = FALSE)

bins <- data.frame(
  category = c(
    "MAF_0",
    "0_to_0.001",
    "0.001_to_0.005",
    "0.005_to_0.01",
    "0.01_to_0.05",
    "0.05_to_0.50"
  ),
  n_markers = c(
    sum(!is.na(af$maf) & af$maf == 0),
    sum(!is.na(af$maf) & af$maf > 0 & af$maf < 0.001),
    sum(!is.na(af$maf) & af$maf >= 0.001 & af$maf < 0.005),
    sum(!is.na(af$maf) & af$maf >= 0.005 & af$maf < 0.01),
    sum(!is.na(af$maf) & af$maf >= 0.01 & af$maf < 0.05),
    sum(!is.na(af$maf) & af$maf >= 0.05 & af$maf <= 0.50)
  )
)

bins$percent <- 100 * bins$n_markers / sum(bins$n_markers)

bins_file <- file.path(outdir, "Ames_panel_raw_maf_bins_from_plink.csv")
write.csv(bins, bins_file, row.names = FALSE)

cat("\nMAF summary:\n")
print(summary(af$maf))

cat("\nMissing summary:\n")
print(summary(af$missing_rate))

cat("\nMAF bins:\n")
print(bins)

cat("\nThreshold counts:\n")
cat("MAF >= 0.0001:", sum(af$maf >= 0.0001, na.rm = TRUE), "\n")
cat("MAF >= 0.0004:", sum(af$maf >= 0.0004, na.rm = TRUE), "\n")
cat("MAF >= 0.001 :", sum(af$maf >= 0.001, na.rm = TRUE), "\n")
cat("MAF >= 0.005 :", sum(af$maf >= 0.005, na.rm = TRUE), "\n")
cat("MAF >= 0.01  :", sum(af$maf >= 0.01, na.rm = TRUE), "\n")
cat("MAF >= 0.05  :", sum(af$maf >= 0.05, na.rm = TRUE), "\n")

cat("\nRare-panel counts:\n")
cat("0.005 <= MAF <= 0.05:", sum(af$maf >= 0.005 & af$maf <= 0.05, na.rm = TRUE), "\n")
cat("0.008 <= MAF <= 0.04:", sum(af$maf >= 0.008 & af$maf <= 0.04, na.rm = TRUE), "\n")
cat("0.01  <= MAF <= 0.05:", sum(af$maf >= 0.01  & af$maf <= 0.05, na.rm = TRUE), "\n")

cat("\nWritten files:\n")
cat(summary_file, "\n")
cat(bins_file, "\n")
RSCRIPT

echo "Finished: $(date)"
