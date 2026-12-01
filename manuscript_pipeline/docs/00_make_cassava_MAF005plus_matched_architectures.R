root <- "/u/talissa2/smrf_project"
set.seed(20260818)

X_file <- file.path(root, "cassava_project/data/MAF005plus/cassava_genotype_numeric_additive_MAF005plus.rds")
map_file <- file.path(root, "cassava_project/data/MAF005plus/cassava_marker_map_MAF005plus.csv")
sample_file <- file.path(root, "cassava_project/data/MAF005plus/cassava_sample_ids_MAF005plus.txt")

out_root <- file.path(root, "cassava_project/simulation")

X <- readRDS(X_file)
map <- read.csv(map_file, stringsAsFactors = FALSE)
sample_ids <- readLines(sample_file)

rownames(X) <- sample_ids
map <- map[match(colnames(X), map$marker), ]

stopifnot(nrow(X) == length(sample_ids))
stopifnot(all(map$marker == colnames(X)))

cat("X dim:\n")
print(dim(X))

cat("MAF summary:\n")
print(summary(map$maf))
cat("Markers MAF >= 0.05:", sum(map$maf >= 0.05, na.rm = TRUE), "\n")
cat("Markers 0.005 <= MAF < 0.05:", sum(map$maf >= 0.005 & map$maf < 0.05, na.rm = TRUE), "\n")

used <- character(0)

pick_by_target_maf <- function(target_maf, require_het = FALSE) {
  pool <- map[
    !(map$marker %in% used) &
      !is.na(map$maf) &
      !is.na(map$missing_rate) &
      map$missing_rate <= 0.50,
  ]

  if (require_het) {
    het_count <- colSums(X[, pool$marker, drop = FALSE] == 0, na.rm = TRUE)
    pool <- pool[het_count >= 5, ]
  }

  if (nrow(pool) == 0) stop("No candidate markers available.")

  pool$maf_distance <- abs(pool$maf - target_maf)

  ## Prefer not to pick two QTNs sitting right next to each other.
  pool <- pool[order(pool$maf_distance, pool$missing_rate), ]

  chosen <- pool[1, ]
  used <<- unique(c(used, chosen$marker))

  chosen
}

impute_mean <- function(v) {
  v[is.na(v)] <- mean(v, na.rm = TRUE)
  v
}

scale_to_h2 <- function(g, h2) {
  g <- as.numeric(g)
  g <- g - mean(g, na.rm = TRUE)

  vg <- var(g, na.rm = TRUE)
  if (is.na(vg) || vg == 0) stop("Zero genetic variance.")

  ve <- vg * (1 - h2) / h2
  list(g = g, vg = vg, ve = ve)
}

write_pheno <- function(outdir, g, h2) {
  scaled <- scale_to_h2(g, h2)
  g <- scaled$g
  ve <- scaled$ve

  set.seed(10005)

  for (rep_id in 1:100) {
    y <- g + rnorm(length(g), mean = 0, sd = sqrt(ve))

    ph <- data.frame(
      Taxa = rownames(X),
      Trait1 = as.numeric(y)
    )

    out_file <- file.path(
      outdir,
      sprintf("Simulated_Data_Rep%d_Herit_%s.txt", rep_id, h2)
    )

    write.table(ph, out_file, sep = "\t", quote = FALSE, row.names = FALSE)
  }

  scaled
}

write_qtn_single <- function(qtn, effects, file) {
  out <- data.frame(
    rep = 1,
    QTN = seq_len(nrow(qtn)),
    snp = qtn$marker,
    allele = "NA",
    chr = qtn$chr,
    pos = qtn$pos,
    cm = NA,
    maf = qtn$maf,
    target_maf = qtn$target_maf,
    effect = effects
  )

  write.table(out, file, sep = "\t", quote = FALSE, row.names = FALSE)
}

write_qtn_epi <- function(qtn, pair_effects, file) {
  out <- data.frame(
    rep = 1,
    QTN = rep(seq_len(nrow(qtn) / 2), each = 2),
    snp = qtn$marker,
    allele = "NA",
    chr = qtn$chr,
    pos = qtn$pos,
    cm = NA,
    maf = qtn$maf,
    target_maf = qtn$target_maf,
    effect = rep(pair_effects, each = 2)
  )

  write.table(out, file, sep = "\t", quote = FALSE, row.names = FALSE)
}

simulate_additive <- function(name, h2, effects, target_mafs) {
  outdir <- file.path(out_root, name)
  if (dir.exists(outdir)) unlink(outdir, recursive = TRUE)
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

  qtn <- do.call(rbind, lapply(target_mafs, pick_by_target_maf, require_het = FALSE))
  qtn$target_maf <- target_mafs

  G <- sapply(qtn$marker, function(m) impute_mean(X[, m]))
  g <- as.numeric(G %*% effects)

  write_qtn_single(qtn, effects, file.path(outdir, "Additive_Selected_QTNs.txt"))
  scaled <- write_pheno(outdir, g, h2)

  sink(file.path(outdir, "Log_Sim.txt"))
  cat("Scenario:", name, "\n")
  cat("Architecture: additive\n")
  cat("h2:", h2, "\n")
  cat("effects:", paste(effects, collapse = ", "), "\n")
  cat("target_mafs:", paste(target_mafs, collapse = ", "), "\n")
  cat("vg:", scaled$vg, "\n")
  cat("ve:", scaled$ve, "\n")
  print(qtn)
  sink()

  cat("\nDone:", name, "\n")
  print(qtn[, c("marker", "chr", "pos", "maf", "target_maf")])
}

simulate_dominance <- function(name, h2, effects, target_mafs) {
  outdir <- file.path(out_root, name)
  if (dir.exists(outdir)) unlink(outdir, recursive = TRUE)
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

  qtn <- do.call(rbind, lapply(target_mafs, pick_by_target_maf, require_het = TRUE))
  qtn$target_maf <- target_mafs

  D <- sapply(qtn$marker, function(m) {
    z <- X[, m]
    d <- ifelse(is.na(z), NA, ifelse(z == 0, 1, 0))
    impute_mean(d)
  })

  g <- as.numeric(D %*% effects)

  write_qtn_single(qtn, effects, file.path(outdir, "Dominance_Selected_QTNs.txt"))
  scaled <- write_pheno(outdir, g, h2)

  sink(file.path(outdir, "Log_Sim.txt"))
  cat("Scenario:", name, "\n")
  cat("Architecture: dominance\n")
  cat("h2:", h2, "\n")
  cat("effects:", paste(effects, collapse = ", "), "\n")
  cat("target_mafs:", paste(target_mafs, collapse = ", "), "\n")
  cat("vg:", scaled$vg, "\n")
  cat("ve:", scaled$ve, "\n")
  print(qtn)
  sink()

  cat("\nDone:", name, "\n")
  print(qtn[, c("marker", "chr", "pos", "maf", "target_maf")])
}

simulate_epistasis <- function(name, h2, pair_effects, target_mafs) {
  outdir <- file.path(out_root, name)
  if (dir.exists(outdir)) unlink(outdir, recursive = TRUE)
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

  qtn <- do.call(rbind, lapply(target_mafs, pick_by_target_maf, require_het = FALSE))
  qtn$target_maf <- target_mafs

  g <- rep(0, nrow(X))

  for (p in seq_along(pair_effects)) {
    m1 <- qtn$marker[(2 * p) - 1]
    m2 <- qtn$marker[2 * p]

    x1 <- impute_mean(X[, m1])
    x2 <- impute_mean(X[, m2])

    g <- g + pair_effects[p] * (x1 * x2)
  }

  write_qtn_epi(qtn, pair_effects, file.path(outdir, "Epistatic_Selected_QTNs.txt"))
  scaled <- write_pheno(outdir, g, h2)

  sink(file.path(outdir, "Log_Sim.txt"))
  cat("Scenario:", name, "\n")
  cat("Architecture: epistasis\n")
  cat("h2:", h2, "\n")
  cat("n_pairs:", length(pair_effects), "\n")
  cat("pair_effects:", paste(pair_effects, collapse = ", "), "\n")
  cat("target_mafs:", paste(target_mafs, collapse = ", "), "\n")
  cat("vg:", scaled$vg, "\n")
  cat("ve:", scaled$ve, "\n")
  print(qtn)
  sink()

  cat("\nDone:", name, "\n")
  print(qtn[, c("marker", "chr", "pos", "maf", "target_maf")])
}

## ============================================================
## Maize-matched scenarios from the QTN table
## ============================================================

simulate_additive(
  name = "cassava_MAF005plus_matched_strong_additive",
  h2 = 0.99,
  effects = c(0.8000, 0.6400),
  target_mafs = c(0.0586, 0.0599)
)

simulate_additive(
  name = "cassava_MAF005plus_matched_weak_additive",
  h2 = 0.10,
  effects = c(0.1000, 0.0100),
  target_mafs = c(0.0031, 0.0049)
)

simulate_dominance(
  name = "cassava_MAF005plus_matched_strong_dominance",
  h2 = 0.90,
  effects = c(0.8000, 0.6400, 0.5120, 0.4096),
  target_mafs = c(0.0071, 0.0067, 0.0067, 0.0044)
)

simulate_dominance(
  name = "cassava_MAF005plus_matched_weak_dominance",
  h2 = 0.10,
  effects = c(0.2000, 0.0400, 0.0080, 0.0016),
  target_mafs = c(0.0133, 0.0355, 0.0390, 0.0098)
)

simulate_epistasis(
  name = "cassava_MAF005plus_matched_epistasis",
  h2 = 0.60,
  pair_effects = c(0.5000, 0.2500, 0.1250, 0.0625),
  target_mafs = c(
    0.0195, 0.0266,
    0.0084, 0.0089,
    0.0115, 0.0115,
    0.0106, 0.0364
  )
)

cat("\nAll cassava MAF005plus matched scenarios created.\n")
