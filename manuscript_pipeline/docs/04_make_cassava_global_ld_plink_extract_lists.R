## ============================================================
## Convert cassava GLOBAL LD marker lists to PLINK BIM IDs
## Uses chr:pos matching between global_ld marker_map and GEMMA BIM
## ============================================================

root <- "/u/talissa2/smrf_project"

bim_file <- file.path(root, "gemma_runs/cassava/plink/cassava_rare_MAF005_05.bim")

scenarios <- c("cassava_strong_additive", "cassava_weak_additive")
tags <- c("0p1", "0p3", "0p5", "0p7")

bim <- read.table(bim_file, stringsAsFactors = FALSE)
colnames(bim) <- c("chr", "plink_id", "cm", "pos", "a1", "a2")

bim$key <- paste(bim$chr, bim$pos, sep = ":")

cat("BIM markers:", nrow(bim), "\n")
cat("Example BIM IDs:\n")
print(head(bim[, c("chr", "pos", "plink_id")]))

for (scenario in scenarios) {
  base_dir <- file.path(root, "cassava_project/data/global_ld_windows", scenario)
  outdir <- file.path(base_dir, "plink_snp_lists")
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

  cat("\n============================================================\n")
  cat("Scenario:", scenario, "\n")

  for (tag in tags) {
    cat("\n==============================\n")
    cat("tag:", tag, "\n")

    map_file <- file.path(
      base_dir,
      paste0(scenario, "_global_ld_r2_", tag, "_marker_map.csv")
    )

    if (!file.exists(map_file)) {
      stop("Missing marker map: ", map_file)
    }

    map <- read.csv(map_file, stringsAsFactors = FALSE, check.names = FALSE)

    id_col <- intersect(c("marker", "snp", "rs", "id", "SNP"), colnames(map))[1]
    chr_col <- intersect(c("chr", "chrom", "chromosome", "Chromosome"), colnames(map))[1]
    pos_col <- intersect(c("pos", "position", "bp", "Position"), colnames(map))[1]

    if (is.na(id_col)) stop("Could not find marker ID column in ", map_file)
    if (is.na(chr_col)) stop("Could not find chr column in ", map_file)
    if (is.na(pos_col)) stop("Could not find pos column in ", map_file)

    map$key <- paste(map[[chr_col]], map[[pos_col]], sep = ":")

    m <- match(map$key, bim$key)
    plink_ids <- bim$plink_id[m]
    plink_ids <- unique(plink_ids[!is.na(plink_ids)])

    cat("Markers in global LD map:", nrow(map), "\n")
    cat("Matched PLINK IDs:", length(plink_ids), "\n")

    if (length(plink_ids) == 0) {
      cat("Example global LD map IDs:\n")
      print(head(map[, c(id_col, chr_col, pos_col)]))
      stop("No PLINK IDs matched for ", scenario, " ", tag)
    }

    out_file <- file.path(outdir, paste0("extract_r2_", tag, "_plink_ids.txt"))
    writeLines(plink_ids, out_file)

    cat("Written:", out_file, "\n")
  }
}
