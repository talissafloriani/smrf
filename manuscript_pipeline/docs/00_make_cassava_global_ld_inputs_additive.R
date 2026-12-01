## ============================================================
## Cassava GLOBAL LD inputs around additive QTNs
## Matches maize strong additive LD logic:
## calculate r2 between each QTN and all genome-wide markers
## ============================================================

root <- "/u/talissa2/smrf_project"

X_file <- file.path(root, "cassava_project/data/cassava_genotype_numeric_additive_filtered_for_K.rds")
map_file <- file.path(root, "cassava_project/data/cassava_marker_map_filtered_for_K.csv")

scenarios <- data.frame(
  scenario = c("cassava_strong_additive", "cassava_weak_additive"),
  qtn_file = c(
    "cassava_project/simulation/cassava_strong_additive/Additive_Selected_QTNs.txt",
    "cassava_project/simulation/cassava_weak_additive/Additive_Selected_QTNs.txt"
  ),
  stringsAsFactors = FALSE
)

thresholds <- c(0.1, 0.3, 0.5, 0.7)

cat("Reading genotype:\n", X_file, "\n")
X <- readRDS(X_file)

cat("Reading marker map:\n", map_file, "\n")
map <- read.csv(map_file, stringsAsFactors = FALSE, check.names = FALSE)

cat("Genotype dimensions:\n")
print(dim(X))

cat("Map columns:\n")
print(colnames(map))

id_col <- intersect(c("snp", "marker", "rs", "id", "SNP"), colnames(map))[1]
chr_col <- intersect(c("chr", "chrom", "chromosome", "Chromosome"), colnames(map))[1]
pos_col <- intersect(c("pos", "position", "bp", "Position"), colnames(map))[1]

if (is.na(id_col)) stop("Could not find marker ID column in map.")
if (is.na(chr_col)) stop("Could not find chromosome column in map.")
if (is.na(pos_col)) stop("Could not find position column in map.")

map <- map[map[[id_col]] %in% colnames(X), , drop = FALSE]

calc_r2_to_qtn_global <- function(X, qtn_marker) {
  qtn_vec <- X[, qtn_marker]
  out <- numeric(ncol(X))
  names(out) <- colnames(X)

  ok_qtn <- !is.na(qtn_vec)

  for (j in seq_len(ncol(X))) {
    xj <- X[, j]
    ok <- ok_qtn & !is.na(xj)

    if (sum(ok) < 10) {
      out[j] <- NA_real_
      next
    }

    if (sd(qtn_vec[ok]) == 0 || sd(xj[ok]) == 0) {
      out[j] <- NA_real_
      next
    }

    r <- suppressWarnings(cor(qtn_vec[ok], xj[ok]))
    out[j] <- r^2
  }

  out
}

for (s in seq_len(nrow(scenarios))) {
  scenario <- scenarios$scenario[s]
  qtn_file <- file.path(root, scenarios$qtn_file[s])

  cat("\n============================================================\n")
  cat("Scenario:", scenario, "\n")
  cat("QTN file:", qtn_file, "\n")

  qtn <- read.table(
    qtn_file,
    header = TRUE,
    sep = "\t",
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  qtn_ids <- qtn$snp

  cat("QTNs:\n")
  print(qtn_ids)

  missing_qtn <- qtn_ids[!(qtn_ids %in% colnames(X))]
  if (length(missing_qtn) > 0) {
    cat("Missing QTNs:\n")
    print(missing_qtn)
    stop("Some QTNs are missing from genotype matrix.")
  }

  outdir <- file.path(root, "cassava_project/data/global_ld_windows", scenario)
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

  ld_all <- list()

  for (q in qtn_ids) {
    cat("\nCalculating genome-wide LD for QTN:", q, "\n")

    r2 <- calc_r2_to_qtn_global(X, q)

    qtn_map <- map[match(q, map[[id_col]]), , drop = FALSE]

    tmp <- data.frame(
      Locus1 = qtn_map[[chr_col]][1],
      Position1 = qtn_map[[pos_col]][1],
      Site1 = NA_integer_,
      Locus2 = map[[chr_col]][match(names(r2), map[[id_col]])],
      Position2 = map[[pos_col]][match(names(r2), map[[id_col]])],
      Site2 = NA_integer_,
      Dist_bp = ifelse(
        map[[chr_col]][match(names(r2), map[[id_col]])] == qtn_map[[chr_col]][1],
        abs(map[[pos_col]][match(names(r2), map[[id_col]])] - qtn_map[[pos_col]][1]),
        NA
      ),
      R.2 = as.numeric(r2),
      DPrime = NA_real_,
      pDiseq = NA_real_,
      N = NA_integer_,
      QTN = q,
      marker = names(r2),
      stringsAsFactors = FALSE
    )

    ld_all[[q]] <- tmp
  }

  ld <- do.call(rbind, ld_all)

  all_file <- file.path(outdir, paste0(scenario, "_GLOBAL_LD_QTN_ALL_combined.csv"))
  write.csv(ld, all_file, row.names = FALSE)

  cat("Global LD full file written:\n")
  cat(all_file, "\n")

  snp_list_dir <- file.path(outdir, "snp_lists")
  dir.create(snp_list_dir, recursive = TRUE, showWarnings = FALSE)

  summary_list <- list()

  for (thr in thresholds) {
    tag <- gsub("\\.", "p", as.character(thr))

    ld_thr <- ld[!is.na(ld$R.2) & ld$R.2 >= thr, , drop = FALSE]
    ld_thr$r2_thr <- thr

    ## Equivalent to maize extract lists: markers in LD plus exact QTNs
    keep_markers <- unique(c(ld_thr$marker, qtn_ids))
    keep_markers <- keep_markers[keep_markers %in% colnames(X)]

    X_sub <- X[, keep_markers, drop = FALSE]
    map_sub <- map[match(keep_markers, map[[id_col]]), , drop = FALSE]

    ld_out <- file.path(
      outdir,
      paste0(
        "LD_QTN_ALL_r2_ge_",
        thr,
        "_combined.csv"
      )
    )

    snp_out <- file.path(
      snp_list_dir,
      paste0("extract_r2_", tag, ".txt")
    )

    x_out <- file.path(
      outdir,
      paste0(scenario, "_global_ld_r2_", tag, "_genotype.rds")
    )

    map_out <- file.path(
      outdir,
      paste0(scenario, "_global_ld_r2_", tag, "_marker_map.csv")
    )

    write.csv(ld_thr, ld_out, row.names = FALSE)
    writeLines(keep_markers, snp_out)
    saveRDS(X_sub, x_out)
    write.csv(map_sub, map_out, row.names = FALSE)

    summary_list[[tag]] <- data.frame(
      scenario = scenario,
      threshold = thr,
      tag = tag,
      n_ld_rows = nrow(ld_thr),
      n_markers = length(keep_markers),
      qtns_retained = sum(qtn_ids %in% keep_markers),
      ld_file = ld_out,
      snp_list = snp_out,
      genotype_file = x_out,
      map_file = map_out,
      stringsAsFactors = FALSE
    )

    cat("\n==============================\n")
    cat("Scenario:", scenario, "\n")
    cat("Threshold:", thr, "\n")
    cat("LD rows:", nrow(ld_thr), "\n")
    cat("Markers kept:", length(keep_markers), "\n")
    cat("QTNs retained:", sum(qtn_ids %in% keep_markers), "/", length(qtn_ids), "\n")
  }

  summary_df <- do.call(rbind, summary_list)
  summary_file <- file.path(outdir, paste0(scenario, "_global_ld_input_summary.csv"))
  write.csv(summary_df, summary_file, row.names = FALSE)

  cat("\nSummary written:\n")
  cat(summary_file, "\n")
  print(summary_df)
}
