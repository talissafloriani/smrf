## ============================================================
## Manual cassava combined ADE phenotype simulation
## ============================================================

set.seed(51006)

root <- "/u/talissa2/smrf_project"

x_file <- file.path(
  root,
  "cassava_project/data/cassava_genotype_numeric_additive_filtered_for_K.rds"
)

map_file <- file.path(
  root,
  "cassava_project/data/cassava_marker_map_filtered_for_K.csv"
)

sample_file <- file.path(
  root,
  "cassava_project/data/cassava_sample_ids.txt"
)

outdir <- file.path(
  root,
  "cassava_project/simulation/cassava_combined_ADE"
)

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

cat("Reading genotype:\n")
cat(x_file, "\n")

X <- readRDS(x_file)
map <- read.csv(map_file, stringsAsFactors = FALSE, check.names = FALSE)
sample_ids <- readLines(sample_file)

cat("Raw genotype dimensions:\n")
print(dim(X))

## Make sure sample order is correct
X <- X[sample_ids, , drop = FALSE]

## Marker-level summaries
maf <- colMeans(X == 1, na.rm = TRUE)
maf <- pmin(maf, 1 - maf)

missing_rate <- colMeans(is.na(X))

het_count <- colSums(X == 0, na.rm = TRUE)

candidate <- which(
  !is.na(maf) &
    maf >= 0.005 &
    maf <= 0.05 &
    missing_rate <= 0.50 &
    het_count >= 5
)

cat("Candidate markers:\n")
cat(length(candidate), "\n")

if (length(candidate) < 10) {
  stop("Too few candidate markers for combined ADE simulation.")
}

## Pick 6 QTNs total:
## 2 additive, 2 dominance, 2 epistatic markers forming one pair
qtn_idx <- sample(candidate, 6, replace = FALSE)
qtn_ids <- colnames(X)[qtn_idx]

add_qtn <- qtn_ids[1:2]
dom_qtn <- qtn_ids[3:4]
epi_qtn <- qtn_ids[5:6]

cat("Selected additive QTNs:\n")
print(add_qtn)
cat("Selected dominance QTNs:\n")
print(dom_qtn)
cat("Selected epistatic QTNs:\n")
print(epi_qtn)

## Helper to get marker info
get_info <- function(ids, effect_type, effect_value, pair_id = NA_integer_) {
  out <- data.frame(
    rep = 1,
    snp = ids,
    allele = NA,
    chr = NA,
    pos = NA,
    cm = NA,
    maf = maf[ids],
    missing_rate = missing_rate[ids],
    het_count = het_count[ids],
    effect_type = effect_type,
    effect = effect_value,
    pair_id = pair_id,
    stringsAsFactors = FALSE
  )
  
  if ("snp" %in% colnames(map)) {
    m <- match(ids, map$snp)
  } else if ("marker" %in% colnames(map)) {
    m <- match(ids, map$marker)
  } else if ("rs" %in% colnames(map)) {
    m <- match(ids, map$rs)
  } else {
    m <- rep(NA_integer_, length(ids))
  }
  
  if (any(!is.na(m))) {
    cn <- colnames(map)
    
    chr_col <- intersect(c("chr", "chrom", "chromosome"), cn)
    pos_col <- intersect(c("pos", "position", "bp"), cn)
    allele_col <- intersect(c("allele", "alleles"), cn)
    
    if (length(chr_col) > 0) out$chr <- map[[chr_col[1]]][m]
    if (length(pos_col) > 0) out$pos <- map[[pos_col[1]]][m]
    if (length(allele_col) > 0) out$allele <- map[[allele_col[1]]][m]
  }
  
  out
}

qtn_table <- rbind(
  get_info(add_qtn, "A", c(0.20, 0.10), NA_integer_),
  get_info(dom_qtn, "D", c(0.20, 0.10), NA_integer_),
  get_info(epi_qtn, "E", c(0.15, 0.15), 1L)
)

write.table(
  qtn_table,
  file = file.path(outdir, "Combined_Selected_QTNs.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

## Impute missing genotype values by marker mean for phenotype generation
X_imp <- X[, qtn_ids, drop = FALSE]

for (j in seq_len(ncol(X_imp))) {
  miss <- is.na(X_imp[, j])
  if (any(miss)) {
    X_imp[miss, j] <- mean(X_imp[, j], na.rm = TRUE)
  }
}

## Genotype encodings:
## Additive: X = -1, 0, 1
## Dominance: heterozygote indicator, X == 0
## Epistasis: product between the two epistatic marker additive encodings

h2 <- 0.30
nrep <- 100

for (rep in seq_len(nrep)) {
  g_add <- 0.20 * X_imp[, add_qtn[1]] +
    0.10 * X_imp[, add_qtn[2]]
  
  g_dom <- 0.20 * as.numeric(X_imp[, dom_qtn[1]] == 0) +
    0.10 * as.numeric(X_imp[, dom_qtn[2]] == 0)
  
  g_epi <- 0.15 * X_imp[, epi_qtn[1]] * X_imp[, epi_qtn[2]]
  
  g <- as.numeric(g_add + g_dom + g_epi)
  g <- g - mean(g)
  
  vg <- var(g)
  
  if (is.na(vg) || vg <= 0) {
    stop("Genetic variance is zero or NA.")
  }
  
  ve <- vg * (1 - h2) / h2
  
  e <- rnorm(length(g), mean = 0, sd = sqrt(ve))
  y <- g + e
  
  pheno <- data.frame(
    Taxa = sample_ids,
    Trait1 = y,
    stringsAsFactors = FALSE
  )
  
  outfile <- file.path(
    outdir,
    paste0("Simulated_Data_Rep", rep, "_Herit_0.3.txt")
  )
  
  write.table(
    pheno,
    file = outfile,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
}

writeLines(
  c(
    "Manual combined ADE cassava simulation",
    paste0("Date: ", Sys.time()),
    paste0("Samples: ", nrow(X)),
    paste0("Markers in genotype: ", ncol(X)),
    paste0("h2: ", h2),
    paste0("replicates: ", nrep),
    paste0("additive_QTNs: ", paste(add_qtn, collapse = ", ")),
    paste0("dominance_QTNs: ", paste(dom_qtn, collapse = ", ")),
    paste0("epistasis_QTNs: ", paste(epi_qtn, collapse = ", "))
  ),
  con = file.path(outdir, "Log_Sim_manual_combined_ADE.txt")
)

cat("Done.\n")
cat("Output directory:\n")
cat(outdir, "\n")
cat("Phenotype files:\n")
cat(length(list.files(outdir, pattern = "Simulated_Data_Rep.*Herit_0.3.txt")), "\n")
cat("QTN file:\n")
cat(file.path(outdir, "Combined_Selected_QTNs.txt"), "\n")
