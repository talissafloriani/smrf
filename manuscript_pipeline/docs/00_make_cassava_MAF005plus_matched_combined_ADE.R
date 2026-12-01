## ============================================================
## Cassava MAF005plus matched combined ADE scenario
## Single-trait architecture: additive + dominance + epistasis
## h2 = 0.30
## ============================================================

root <- path.expand("~/smrf_project")

X_file <- file.path(root, "cassava_project/data/MAF005plus/cassava_genotype_numeric_additive_MAF005plus.rds")
map_file <- file.path(root, "cassava_project/data/MAF005plus/cassava_marker_map_MAF005plus.csv")
sample_file <- file.path(root, "cassava_project/data/MAF005plus/cassava_sample_ids_MAF005plus.txt")

out_dir <- file.path(root, "cassava_project/simulation/cassava_MAF005plus_matched_combined_ADE")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

set.seed(54030)

X <- readRDS(X_file)
map <- read.csv(map_file, stringsAsFactors = FALSE, check.names = FALSE)
sample_ids <- readLines(sample_file)

if (nrow(X) != length(sample_ids)) {
  stop("nrow(X) does not match sample_ids length.")
}

marker_col <- if ("marker" %in% names(map)) "marker" else if ("snp" %in% names(map)) "snp" else names(map)[1]
maf_col <- if ("maf" %in% names(map)) "maf" else if ("MAF" %in% names(map)) "MAF" else NA
chr_col <- if ("chr" %in% names(map)) "chr" else if ("chromosome" %in% names(map)) "chromosome" else NA
pos_col <- if ("pos" %in% names(map)) "pos" else if ("position" %in% names(map)) "position" else NA

if (is.na(maf_col)) {
  maf <- colMeans(X, na.rm = TRUE) / 2
  maf <- pmin(maf, 1 - maf)
  map$maf <- as.numeric(maf)
  maf_col <- "maf"
}

markers <- as.character(map[[marker_col]])
names(markers) <- markers

missing_rate <- colMeans(is.na(X))
is_variable <- apply(X, 2, function(z) length(unique(z[!is.na(z)])) > 1)

qtn_pool <- data.frame(
  marker = markers,
  chr = if (!is.na(chr_col)) map[[chr_col]] else NA,
  pos = if (!is.na(pos_col)) map[[pos_col]] else NA,
  maf = as.numeric(map[[maf_col]]),
  missing_rate = missing_rate,
  is_variable = is_variable,
  stringsAsFactors = FALSE
)

qtn_pool <- qtn_pool[
  !is.na(qtn_pool$maf) &
    qtn_pool$maf >= 0.005 &
    qtn_pool$maf <= 0.50 &
    qtn_pool$missing_rate <= 0.50 &
    qtn_pool$is_variable,
]

choose_by_maf <- function(target_maf, used, require_het = FALSE) {
  pool <- qtn_pool[!(qtn_pool$marker %in% used), ]

  if (require_het) {
    het_count <- colSums(X[, pool$marker, drop = FALSE] == 1, na.rm = TRUE)
    pool <- pool[het_count >= 5, ]
  }

  pool$dist <- abs(pool$maf - target_maf)
  pool <- pool[order(pool$dist, pool$missing_rate), ]

  if (nrow(pool) == 0) stop("No eligible marker found.")
  pool[1, ]
}

h2 <- 0.30

## Matched to the MAF scale of the maize combined architecture
add_target_mafs <- c(0.0355, 0.0257)
dom_target_mafs <- c(0.0377, 0.0133)
epi_target_mafs <- c(0.0195, 0.0266)

add_effects <- c(0.2000, 0.1000)
dom_effects <- c(0.2000, 0.1000)
epi_effect <- 0.1500

used <- character(0)

add_qtn <- do.call(rbind, lapply(seq_along(add_target_mafs), function(i) {
  q <- choose_by_maf(add_target_mafs[i], used, require_het = FALSE)
  used <<- c(used, q$marker)
  data.frame(
    QTN = paste0("A", i),
    marker = q$marker,
    chr = q$chr,
    pos = q$pos,
    maf = q$maf,
    target_maf = add_target_mafs[i],
    h2 = h2,
    effect = add_effects[i],
    stringsAsFactors = FALSE
  )
}))

dom_qtn <- do.call(rbind, lapply(seq_along(dom_target_mafs), function(i) {
  q <- choose_by_maf(dom_target_mafs[i], used, require_het = TRUE)
  used <<- c(used, q$marker)
  data.frame(
    QTN = paste0("D", i),
    marker = q$marker,
    chr = q$chr,
    pos = q$pos,
    maf = q$maf,
    target_maf = dom_target_mafs[i],
    h2 = h2,
    effect = dom_effects[i],
    stringsAsFactors = FALSE
  )
}))

epi_qtn <- do.call(rbind, lapply(seq_along(epi_target_mafs), function(i) {
  q <- choose_by_maf(epi_target_mafs[i], used, require_het = FALSE)
  used <<- c(used, q$marker)
  data.frame(
    QTN = paste0("E1", ifelse(i == 1, "a", "b")),
    pair = 1,
    marker = q$marker,
    chr = q$chr,
    pos = q$pos,
    maf = q$maf,
    target_maf = epi_target_mafs[i],
    h2 = h2,
    effect = epi_effect,
    stringsAsFactors = FALSE
  )
}))

write.table(add_qtn, file.path(out_dir, "Additive_Selected_QTNs.txt"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(dom_qtn, file.path(out_dir, "Dominance_Selected_QTNs.txt"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(epi_qtn, file.path(out_dir, "Epistatic_Selected_QTNs.txt"),
            sep = "\t", row.names = FALSE, quote = FALSE)

G_add <- X[, add_qtn$marker, drop = FALSE]
G_dom <- X[, dom_qtn$marker, drop = FALSE]
G_epi <- X[, epi_qtn$marker, drop = FALSE]

G_add[is.na(G_add)] <- 0
G_dom[is.na(G_dom)] <- 0
G_epi[is.na(G_epi)] <- 0

D <- ifelse(G_dom == 1, 1, 0)

genetic_value <- as.numeric(G_add %*% add_qtn$effect) +
  as.numeric(D %*% dom_qtn$effect) +
  as.numeric((G_epi[, 1] * G_epi[, 2]) * epi_effect)

genetic_value <- as.numeric(scale(genetic_value))
vg <- var(genetic_value)
ve <- vg * (1 - h2) / h2

for (rep in 1:100) {
  set.seed(54030 + rep)
  y <- genetic_value + rnorm(length(genetic_value), mean = 0, sd = sqrt(ve))

  pheno <- data.frame(
    Taxa = sample_ids,
    phenotype = as.numeric(y)
  )

  write.table(
    pheno,
    file.path(out_dir, sprintf("Simulated_Data_Rep%03d_Herit_0.3.txt", rep)),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
  )
}

cat("Wrote combined scenario to:\n", out_dir, "\n\n")
cat("Additive QTNs:\n")
print(add_qtn)
cat("\nDominance QTNs:\n")
print(dom_qtn)
cat("\nEpistatic QTNs:\n")
print(epi_qtn)
