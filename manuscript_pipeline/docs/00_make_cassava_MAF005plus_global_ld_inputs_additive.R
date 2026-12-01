## ============================================================
## Cassava MAF005plus global LD inputs
## Strong additive and weak additive
## r2 thresholds: 0.1, 0.3, 0.5, 0.7
## ============================================================

root <- path.expand("~/smrf_project")

X_file <- file.path(root, "cassava_project/data/MAF005plus/cassava_genotype_numeric_additive_MAF005plus.rds")
map_file <- file.path(root, "cassava_project/data/MAF005plus/cassava_marker_map_MAF005plus.csv")

out_root <- file.path(root, "cassava_project/data/global_ld_windows_MAF005plus")
dir.create(out_root, recursive = TRUE, showWarnings = FALSE)

thresholds <- c("0p1" = 0.1, "0p3" = 0.3, "0p5" = 0.5, "0p7" = 0.7)

scenarios <- list(
  cassava_MAF005plus_matched_strong_additive = file.path(
    root, "cassava_project/simulation/cassava_MAF005plus_matched_strong_additive/Additive_Selected_QTNs.txt"
  ),
  cassava_MAF005plus_matched_weak_additive = file.path(
    root, "cassava_project/simulation/cassava_MAF005plus_matched_weak_additive/Additive_Selected_QTNs.txt"
  )
)

X <- readRDS(X_file)
map <- read.csv(map_file, stringsAsFactors = FALSE, check.names = FALSE)

marker_col <- if ("marker" %in% names(map)) "marker" else if ("snp" %in% names(map)) "snp" else names(map)[1]
markers <- as.character(map[[marker_col]])

if (!all(colnames(X) %in% markers)) {
  stop("Some genotype markers are missing from map.")
}

map <- map[match(colnames(X), markers), , drop = FALSE]
markers <- colnames(X)

impute_matrix <- function(M) {
  for (j in seq_len(ncol(M))) {
    z <- M[, j]
    if (anyNA(z)) z[is.na(z)] <- mean(z, na.rm = TRUE)
    M[, j] <- z
  }
  M
}

calc_max_r2 <- function(X, qtn_markers, chunk_size = 5000) {
  qtn_markers <- intersect(qtn_markers, colnames(X))
  if (length(qtn_markers) == 0) stop("No QTN markers found in X.")

  max_r2 <- rep(0, ncol(X))
  names(max_r2) <- colnames(X)

  starts <- seq(1, ncol(X), by = chunk_size)

  for (qtn in qtn_markers) {
    cat("  Calculating global LD to QTN:", qtn, "\n")

    q <- X[, qtn]
    q[is.na(q)] <- mean(q, na.rm = TRUE)
    q <- as.numeric(scale(q))

    for (s in starts) {
      e <- min(s + chunk_size - 1, ncol(X))
      Z <- X[, s:e, drop = FALSE]
      Z <- impute_matrix(Z)

      keep_sd <- apply(Z, 2, sd, na.rm = TRUE)
      valid <- which(!is.na(keep_sd) & keep_sd > 0)

      if (length(valid) == 0) next

      Z <- scale(Z[, valid, drop = FALSE])
      r <- as.numeric(crossprod(q, Z) / (length(q) - 1))
      r2 <- r^2

      names(r2) <- colnames(Z)
      max_r2[names(r2)] <- pmax(max_r2[names(r2)], r2)
    }
  }

  max_r2
}

for (sc in names(scenarios)) {
  cat("\n==============================\n")
  cat("Scenario:", sc, "\n")

  qtn <- read.table(scenarios[[sc]], header = TRUE, sep = "\t",
                    stringsAsFactors = FALSE, check.names = FALSE)

  qtn_col <- if ("snp" %in% names(qtn)) "snp" else if ("marker" %in% names(qtn)) "marker" else names(qtn)[1]
  qtn_markers <- as.character(qtn[[qtn_col]])

  cat("QTNs:\n")
  print(qtn_markers)

  max_r2 <- calc_max_r2(X, qtn_markers)

  sc_dir <- file.path(out_root, sc)
  dir.create(sc_dir, recursive = TRUE, showWarnings = FALSE)

  all_ld <- data.frame(
    marker = names(max_r2),
    max_r2_to_qtn = as.numeric(max_r2),
    stringsAsFactors = FALSE
  )

  write.csv(
    all_ld,
    file.path(sc_dir, "global_ld_all_markers_max_r2_to_qtn.csv"),
    row.names = FALSE
  )

  for (lab in names(thresholds)) {
    thr <- thresholds[[lab]]

    keep <- names(max_r2)[max_r2 >= thr]
    keep <- unique(c(keep, qtn_markers))
    keep <- intersect(keep, colnames(X))

    out_dir <- file.path(sc_dir, paste0("r2_", lab))
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

    X_sub <- X[, keep, drop = FALSE]
    map_sub <- map[match(keep, colnames(X)), , drop = FALSE]

    saveRDS(
      X_sub,
      file.path(out_dir, paste0(sc, "_global_ld_r2_", lab, "_X.rds"))
    )

    write.csv(
      map_sub,
      file.path(out_dir, paste0(sc, "_global_ld_r2_", lab, "_map.csv")),
      row.names = FALSE
    )

    writeLines(
      keep,
      file.path(out_dir, paste0(sc, "_global_ld_r2_", lab, "_extract_ids.txt"))
    )

    qtn_check <- data.frame(
      qtn_marker = qtn_markers,
      included = qtn_markers %in% keep,
      stringsAsFactors = FALSE
    )

    write.csv(qtn_check, file.path(out_dir, "qtn_retention_check.csv"), row.names = FALSE)

    cat("  r2 >=", thr, "markers:", length(keep), "\n")
  }
}
