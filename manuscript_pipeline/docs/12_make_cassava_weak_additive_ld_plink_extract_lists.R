root <- "/u/talissa2/smrf_project"

bim_file <- file.path(root, "gemma_runs/cassava/plink/cassava_rare_MAF005_05.bim")
ld_dir <- file.path(root, "cassava_project/data/ld_windows/cassava_weak_additive")
outdir <- file.path(root, "gemma_runs/cassava/plink_ld_weak_additive")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

tags <- c("0p1", "0p3", "0p5", "0p7")

bim <- read.table(bim_file, stringsAsFactors = FALSE)
colnames(bim) <- c("chr", "plink_id", "cm", "pos", "a1", "a2")

for (tag in tags) {
  cat("\n==============================\n")
  cat("LD tag:", tag, "\n")

  map_file <- file.path(ld_dir, paste0("cassava_weak_additive_ld_r2_", tag, "_marker_map.csv"))

  if (!file.exists(map_file)) stop("Missing marker map: ", map_file)

  map <- read.csv(map_file, stringsAsFactors = FALSE, check.names = FALSE)

  chr_col <- intersect(c("chr", "chrom", "chromosome", "Chromosome"), colnames(map))[1]
  pos_col <- intersect(c("pos", "position", "bp", "Position"), colnames(map))[1]

  if (is.na(chr_col)) stop("Could not identify chr column.")
  if (is.na(pos_col)) stop("Could not identify pos column.")

  key_ld <- paste(map[[chr_col]], map[[pos_col]], sep = ":")
  key_bim <- paste(bim$chr, bim$pos, sep = ":")

  m <- match(key_ld, key_bim)
  plink_ids <- unique(bim$plink_id[m])
  plink_ids <- plink_ids[!is.na(plink_ids)]

  cat("LD markers:", nrow(map), "\n")
  cat("Matched PLINK IDs:", length(plink_ids), "\n")

  if (length(plink_ids) == 0) stop("No PLINK IDs matched for tag ", tag)

  out_file <- file.path(outdir, paste0("cassava_weak_additive_ld_r2_", tag, "_extract_ids.txt"))
  writeLines(plink_ids, out_file)

  cat("Written:", out_file, "\n")
}
