root <- "/u/talissa2/smrf_project"

scenarios <- c("cassava_strong_additive", "cassava_weak_additive")
tags <- c("0p1", "0p3", "0p5", "0p7")

for (scenario in scenarios) {
  cat("\n============================================================\n")
  cat(scenario, "\n")

  base_dir <- file.path(root, "cassava_project/data/global_ld_windows", scenario)

  for (tag in tags) {
    cat("\n==============================\n")
    cat("tag:", tag, "\n")

    snp_file <- file.path(base_dir, "snp_lists", paste0("extract_r2_", tag, ".txt"))
    map_file <- file.path(base_dir, paste0(scenario, "_global_ld_r2_", tag, "_marker_map.csv"))

    ids <- readLines(snp_file)
    map <- read.csv(map_file, stringsAsFactors = FALSE, check.names = FALSE)

    cat("map columns:\n")
    print(colnames(map))

    id_col <- intersect(c("snp", "marker", "rs", "id", "SNP"), colnames(map))[1]
    chr_col <- intersect(c("chr", "chrom", "chromosome", "Chromosome"), colnames(map))[1]

    if (is.na(id_col)) stop("Could not find marker ID column in ", map_file)
    if (is.na(chr_col)) stop("Could not find chromosome column in ", map_file)

    map_sub <- map[map[[id_col]] %in% ids, , drop = FALSE]

    cat("n markers in snp list:", length(ids), "\n")
    cat("n markers matched in map:", nrow(map_sub), "\n")
    cat("markers by chromosome:\n")
    print(sort(table(map_sub[[chr_col]])))
  }
}
