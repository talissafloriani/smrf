## ============================================================
## Cassava strong additive LD-window genotype inputs
## r2 thresholds: 0.1, 0.3, 0.5, 0.7
## ============================================================

root <- "/u/talissa2/smrf_project"

x_file <- file.path(
  root,
  "cassava_project/data/cassava_genotype_numeric_additive_filtered_for_K.rds"
)

map_file <- file.path(
  root,
  "cassava_project/data/cassava_marker_map_filtered_for_K.csv"
)

qtn_file <- file.path(
  root,
  "cassava_project/simulation/cassava_strong_additive/Additive_Selected_QTNs.txt"
)

outdir <- file.path(
  root,
  "cassava_project/data/ld_windows/cassava_strong_additive"
)

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

cat("Reading genotype:\n")
cat(x_file, "\n")
X <- readRDS(x_file)

cat("Reading map:\n")
cat(map_file, "\n")
map <- read.csv(map_file, stringsAsFactors = FALSE, check.names = FALSE)

cat("Reading QTN file:\n")
cat(qtn_file, "\n")
qtn <- read.table(qtn_file, header = TRUE, sep = "\t",
                  stringsAsFactors = FALSE, check.names = FALSE)

cat("\nGenotype dimensions:\n")
print(dim(X))

cat("\nMap columns:\n")
print(colnames(map))

cat("\nQTN table:\n")
print(qtn)

## ------------------------------------------------------------
## Identify marker ID column in map
## ------------------------------------------------------------

possible_id_cols <- c("snp", "marker", "rs", "id", "SNP")
id_col <- possible_id_cols[possible_id_cols %in% colnames(map)][1]

if (is.na(id_col)) {
  stop("Could not identify marker ID column in map.")
}

cat("\nUsing marker ID column in map:", id_col, "\n")

## Make sure map only includes markers in X
map <- map[map[[id_col]] %in% colnames(X), , drop = FALSE]

## ------------------------------------------------------------
## Identify chr and pos columns
## ------------------------------------------------------------

possible_chr_cols <- c("chr", "chrom", "chromosome", "Chromosome")
possible_pos_cols <- c("pos", "position", "bp", "Position")

chr_col <- possible_chr_cols[possible_chr_cols %in% colnames(map)][1]
pos_col <- possible_pos_cols[possible_pos_cols %in% colnames(map)][1]

if (is.na(chr_col)) stop("Could not identify chromosome column in map.")
if (is.na(pos_col)) stop("Could not identify position column in map.")

cat("Using chromosome column:", chr_col, "\n")
cat("Using position column:", pos_col, "\n")

## ------------------------------------------------------------
## Get QTN IDs
## ------------------------------------------------------------

qtn_ids <- qtn$snp

missing_qtn <- qtn_ids[!(qtn_ids %in% colnames(X))]

if (length(missing_qtn) > 0) {
  cat("\nMissing QTNs from X:\n")
  print(missing_qtn)
  stop("Some QTNs are missing from genotype matrix.")
}

qtn_map <- map[match(qtn_ids, map[[id_col]]), , drop = FALSE]

cat("\nQTN map:\n")
print(qtn_map)

## ------------------------------------------------------------
## Function to compute pairwise r2 between QTN and all markers
## on same chromosome
## ------------------------------------------------------------

calc_r2_to_qtn <- function(X_chr, qtn_vec) {
  ## X_chr: individuals x markers
  ## qtn_vec: individuals
  
  ok_qtn <- !is.na(qtn_vec)
  
  out <- numeric(ncol(X_chr))
  names(out) <- colnames(X_chr)
  
  for (j in seq_len(ncol(X_chr))) {
    xj <- X_chr[, j]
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

## ------------------------------------------------------------
## Compute LD for each QTN
## ------------------------------------------------------------

ld_all <- list()

for (q in qtn_ids) {
  q_chr <- qtn_map[qtn_map[[id_col]] == q, chr_col][1]
  q_pos <- qtn_map[qtn_map[[id_col]] == q, pos_col][1]
  
  cat("\nProcessing QTN:", q, "\n")
  cat("Chr:", q_chr, "Pos:", q_pos, "\n")
  
  chr_markers <- map[map[[chr_col]] == q_chr, id_col]
  chr_markers <- chr_markers[chr_markers %in% colnames(X)]
  
  cat("Markers on same chromosome:", length(chr_markers), "\n")
  
  X_chr <- X[, chr_markers, drop = FALSE]
  qtn_vec <- X[, q]
  
  r2 <- calc_r2_to_qtn(X_chr, qtn_vec)
  
  tmp <- data.frame(
    qtn = q,
    qtn_chr = q_chr,
    qtn_pos = q_pos,
    marker = names(r2),
    r2 = as.numeric(r2),
    stringsAsFactors = FALSE
  )
  
  tmp <- merge(
    tmp,
    map[, c(id_col, chr_col, pos_col), drop = FALSE],
    by.x = "marker",
    by.y = id_col,
    all.x = TRUE
  )
  
  colnames(tmp)[colnames(tmp) == chr_col] <- "marker_chr"
  colnames(tmp)[colnames(tmp) == pos_col] <- "marker_pos"
  
  tmp$distance_bp <- abs(tmp$marker_pos - tmp$qtn_pos)
  
  ld_all[[q]] <- tmp
}

ld <- do.call(rbind, ld_all)

ld_file <- file.path(outdir, "cassava_strong_additive_qtn_ld_all_same_chr.csv")
write.csv(ld, ld_file, row.names = FALSE)

cat("\nFull LD table written:\n")
cat(ld_file, "\n")

## ------------------------------------------------------------
## Create genotype subsets by r2 threshold
## ------------------------------------------------------------

thresholds <- c(0.1, 0.3, 0.5, 0.7)

summary_list <- list()

for (thr in thresholds) {
  tag <- gsub("\\.", "p", as.character(thr))
  
  keep_markers <- unique(ld$marker[!is.na(ld$r2) & ld$r2 >= thr])
  
  ## Always force-keep the exact QTNs
  keep_markers <- unique(c(qtn_ids, keep_markers))
  keep_markers <- keep_markers[keep_markers %in% colnames(X)]
  
  X_sub <- X[, keep_markers, drop = FALSE]
  map_sub <- map[match(keep_markers, map[[id_col]]), , drop = FALSE]
  
  x_out <- file.path(
    outdir,
    paste0("cassava_strong_additive_ld_r2_", tag, "_genotype.rds")
  )
  
  map_out <- file.path(
    outdir,
    paste0("cassava_strong_additive_ld_r2_", tag, "_marker_map.csv")
  )
  
  marker_out <- file.path(
    outdir,
    paste0("cassava_strong_additive_ld_r2_", tag, "_markers.txt")
  )
  
  saveRDS(X_sub, x_out)
  write.csv(map_sub, map_out, row.names = FALSE)
  writeLines(keep_markers, marker_out)
  
  summary_list[[tag]] <- data.frame(
    threshold = thr,
    tag = tag,
    n_markers = ncol(X_sub),
    n_samples = nrow(X_sub),
    qtns_retained = sum(qtn_ids %in% colnames(X_sub)),
    genotype_file = x_out,
    map_file = map_out,
    marker_file = marker_out,
    stringsAsFactors = FALSE
  )
  
  cat("\n====================================\n")
  cat("r2 threshold:", thr, "\n")
  cat("Markers kept:", ncol(X_sub), "\n")
  cat("QTNs retained:", sum(qtn_ids %in% colnames(X_sub)), "/", length(qtn_ids), "\n")
  cat("Saved genotype:", x_out, "\n")
}

summary_df <- do.call(rbind, summary_list)

summary_file <- file.path(outdir, "cassava_strong_additive_ld_input_summary.csv")
write.csv(summary_df, summary_file, row.names = FALSE)

cat("\n====================================\n")
cat("LD input summary written:\n")
cat(summary_file, "\n")
print(summary_df)
