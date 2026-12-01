#!/usr/bin/env Rscript

## ============================================================
## 08_run_smrf_sorghum_test_rep1.R
## Test SMRF on sorghum strong additive rep 1
## MAF filtering is done INSIDE this script.
## No filtered genotype file is created.
## ============================================================

.libPaths(c("~/smrf_project/Rlibs", .libPaths()))

suppressPackageStartupMessages({
  library(data.table)
})

project_root <- path.expand("~/smrf_project")

## ============================================================
## Source SMRF functions
## ============================================================

source(file.path(project_root, "docs/01_io_utils.R"))
source(file.path(project_root, "docs/02_preprocess.R"))
source(file.path(project_root, "docs/03_mixed_model.R"))
source(file.path(project_root, "docs/04_tree_core_new.R"))
source(file.path(project_root, "docs/05_mrf_fit.R"))
source(file.path(project_root, "docs/06_feature_importance_new.R"))
source(file.path(project_root, "docs/07_permutation_tests.R"))

if (!exists("fit_mixed_random_forest")) {
  stop("fit_mixed_random_forest() not found after sourcing function files.")
}

if (!exists("residual_perm_test")) {
  stop("residual_perm_test() not found after sourcing function files.")
}

## ============================================================
## Simple split-frequency feature importance
## Same logic used in maize SMRF scripts
## ============================================================

compute_feature_importance_simple <- function(trees, n_features) {
  importance <- numeric(n_features)
  
  walk_tree <- function(node) {
    if (is.null(node)) return(NULL)
    
    if (!is.null(node$feature_index)) {
      importance[node$feature_index] <<- importance[node$feature_index] + 1
    }
    
    if (!is.null(node$left)) walk_tree(node$left)
    if (!is.null(node$right)) walk_tree(node$right)
    
    return(NULL)
  }
  
  for (tr in trees) {
    walk_tree(tr)
  }
  
  importance
}

## ============================================================
## Settings
## ============================================================

scenario <- "sorghum_strong_additive"
rep_id <- 1
h2_label <- "0.99"

## Fast test settings
n_trees <- 50
max_depth <- 10

## Set perm_B to 0 for quick SMRF-only test.
## Later we change to 100 or 1000.
perm_B <- 0

## MAF/missing filter used inside SMRF script
maf_min <- 0.01
max_missing <- 0.20

set.seed(41001 + rep_id)

out_dir <- file.path(
  project_root,
  "sorghum_project/results",
  scenario,
  sprintf("rep_%03d", rep_id)
)

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

cat("====================================\n")
cat("Running SMRF sorghum test\n")
cat("Scenario:", scenario, "\n")
cat("Rep:", rep_id, "\n")
cat("Trees:", n_trees, "\n")
cat("Max depth:", max_depth, "\n")
cat("Permutations:", perm_B, "\n")
cat("MAF filter:", maf_min, "\n")
cat("Max missing:", max_missing, "\n")
cat("Output:", out_dir, "\n")
cat("====================================\n")

## ============================================================
## Load data
## ============================================================

geno_file <- file.path(
  project_root,
  "sorghum_project/data/sorghum_genotype_numeric_additive_filtered_for_K.rds"
)

K_file <- file.path(
  project_root,
  "sorghum_project/data/sorghum_K.rds"
)

pheno_file <- file.path(
  project_root,
  "sorghum_project/simulation",
  scenario,
  paste0("Simulated_Data_Rep", rep_id, "_Herit_", h2_label, ".txt")
)

qtn_file <- file.path(
  project_root,
  "sorghum_project/simulation",
  scenario,
  "Additive_Selected_QTNs.txt"
)

cat("\nInput files:\n")
cat("Genotype:", geno_file, "\n")
cat("K:", K_file, "\n")
cat("Phenotype:", pheno_file, "\n")
cat("QTN:", qtn_file, "\n")

if (!file.exists(geno_file)) stop("Missing genotype file: ", geno_file)
if (!file.exists(K_file)) stop("Missing K file: ", K_file)
if (!file.exists(pheno_file)) stop("Missing phenotype file: ", pheno_file)
if (!file.exists(qtn_file)) stop("Missing QTN file: ", qtn_file)

X <- readRDS(geno_file)
K <- readRDS(K_file)
pheno <- fread(pheno_file, data.table = FALSE, check.names = FALSE)
qtn <- fread(qtn_file, data.table = FALSE)

id_col <- colnames(pheno)[1]
y_col <- colnames(pheno)[2]

ids <- pheno[[id_col]]
y <- pheno[[y_col]]
names(y) <- ids

cat("\nRaw dimensions:\n")
cat("X:", dim(X), "\n")
cat("K:", dim(K), "\n")
cat("Phenotype:", dim(pheno), "\n")

cat("\nQTN table:\n")
print(qtn)

qtn_snps <- unique(qtn$snp)

## ============================================================
## Align IDs
## ============================================================

common_ids <- Reduce(intersect, list(rownames(X), rownames(K), ids))

cat("\nID matching:\n")
cat("IDs in X:", nrow(X), "\n")
cat("IDs in K:", nrow(K), "\n")
cat("IDs in phenotype:", length(ids), "\n")
cat("Common IDs:", length(common_ids), "\n")

if (length(common_ids) == 0) {
  stop("No common IDs among X, K, and phenotype.")
}

X <- X[common_ids, , drop = FALSE]
K <- K[common_ids, common_ids, drop = FALSE]
y <- y[common_ids]

## ============================================================
## Marker filtering INSIDE SMRF script
## MAF/missing filter + force keep QTNs
## ============================================================

cat("\n===== INTERNAL MARKER FILTERING =====\n")

calc_maf <- function(z) {
  z <- z[!is.na(z)]
  if (length(z) == 0) return(NA_real_)
  
  ## Current X coding is approximately -1 / 1.
  p <- mean((z + 1) / 2)
  min(p, 1 - p)
}

missing_rate <- colMeans(is.na(X))
maf <- apply(X, 2, calc_maf)

is_variable <- apply(X, 2, function(z) {
  zz <- z[!is.na(z)]
  length(zz) > 1 && length(unique(zz)) > 1
})

pass_maf <- !is.na(maf) & maf >= maf_min
pass_missing <- missing_rate <= max_missing
is_qtn <- colnames(X) %in% qtn_snps

keep <- (is_variable & pass_maf & pass_missing) | is_qtn

cat("Markers before filtering:", ncol(X), "\n")
cat("Variable markers:", sum(is_variable), "\n")
cat("Passing MAF:", sum(pass_maf), "\n")
cat("Passing missing:", sum(pass_missing), "\n")
cat("QTNs found in X:", sum(is_qtn), "\n")
cat("Markers kept final:", sum(keep), "\n")

filter_summary <- data.frame(
  marker = colnames(X),
  maf = maf,
  missing_rate = missing_rate,
  is_variable = is_variable,
  pass_maf = pass_maf,
  pass_missing = pass_missing,
  is_qtn = is_qtn,
  kept = keep
)

fwrite(
  filter_summary,
  file.path(out_dir, "internal_maf_missing_filter_summary.csv")
)

cat("\nQTN retention check:\n")
print(data.frame(
  snp = qtn_snps,
  in_original_X = qtn_snps %in% colnames(X),
  kept_after_filter = qtn_snps %in% colnames(X)[keep],
  maf = maf[match(qtn_snps, colnames(X))],
  missing_rate = missing_rate[match(qtn_snps, colnames(X))]
))

if (any(!(qtn_snps %in% colnames(X)[keep]))) {
  stop("At least one QTN was not retained after filtering. Stop before SMRF.")
}

X_filtered <- X[, keep, drop = FALSE]

## Mean-impute remaining missing values after filtering
for (j in seq_len(ncol(X_filtered))) {
  miss <- is.na(X_filtered[, j])
  if (any(miss)) {
    X_filtered[miss, j] <- mean(X_filtered[, j], na.rm = TRUE)
  }
}

cat("\nFinal dimensions after internal filtering:\n")
cat("X_filtered:", dim(X_filtered), "\n")
cat("K:", dim(K), "\n")
cat("y:", length(y), "\n")

write.csv(
  qtn,
  file.path(out_dir, "qtn_table.csv"),
  row.names = FALSE
)

save(
  y,
  X_filtered,
  K,
  qtn,
  common_ids,
  maf_min,
  max_missing,
  filter_summary,
  file = file.path(out_dir, "mrf_inputs_used.RData")
)

## ============================================================
## Fit SMRF
## ============================================================

cat("\n===== FITTING SMRF =====\n")

fit_result <- fit_mixed_random_forest(
  X = X_filtered,
  y = y,
  K = K,
  n_estimators = n_trees,
  max_depth = max_depth
)

saveRDS(
  fit_result,
  file.path(out_dir, "mrf_fit.rds")
)

cat("SMRF fit completed.\n")

## ============================================================
## Feature importance
## ============================================================

cat("\n===== FEATURE IMPORTANCE =====\n")

fi <- compute_feature_importance_simple(
  trees = fit_result$trees,
  n_features = ncol(X_filtered)
)

feature_importance_df <- data.frame(
  marker = colnames(X_filtered),
  importance = as.numeric(fi)
)

feature_importance_df <- feature_importance_df[
  order(feature_importance_df$importance, decreasing = TRUE),
]

feature_importance_df$rank <- seq_len(nrow(feature_importance_df))

write.csv(
  feature_importance_df,
  file.path(out_dir, "feature_importance.csv"),
  row.names = FALSE
)

cat("Top feature importance:\n")
print(head(feature_importance_df, 20))

qtn_rank <- data.frame(
  snp = qtn_snps,
  in_X = qtn_snps %in% feature_importance_df$marker,
  rank = match(qtn_snps, feature_importance_df$marker),
  importance = feature_importance_df$importance[
    match(qtn_snps, feature_importance_df$marker)
  ]
)

write.csv(
  qtn_rank,
  file.path(out_dir, "qtn_rank_summary.csv"),
  row.names = FALSE
)

cat("\nQTN rank summary:\n")
print(qtn_rank)

## ============================================================
## Optional permutation test
## Uses the SAME X_filtered from above
## ============================================================

if (perm_B > 0) {
  
  cat("\n===== PERMUTATION TEST =====\n")
  
  perm_res <- residual_perm_test(
    y = y,
    X = X_filtered,
    K = K,
    B = perm_B,
    test_frac = 0.30,
    rf_trees = n_trees,
    seed = 51001 + rep_id
  )
  
  saveRDS(
    perm_res,
    file.path(out_dir, "perm_res.rds")
  )
  
  perm_summary <- data.frame(
    scenario = scenario,
    rep = rep_id,
    B = perm_B,
    T_obs = perm_res$T_obs,
    p_emp = perm_res$p_emp,
    mse_null = perm_res$mse_null,
    mse_full = perm_res$mse_full
  )
  
  write.csv(
    perm_summary,
    file.path(out_dir, "perm_summary.csv"),
    row.names = FALSE
  )
  
  write.csv(
    data.frame(T_perm = perm_res$T_perm),
    file.path(out_dir, "perm_distribution.csv"),
    row.names = FALSE
  )
  
  cat("\nPermutation summary:\n")
  print(perm_summary)
  
} else {
  cat("\n===== SKIPPING PERMUTATION TEST FOR FAST SMRF TEST =====\n")
}

## ============================================================
## Summary
## ============================================================

mrf_summary <- data.frame(
  scenario = scenario,
  rep = rep_id,
  n_individuals = length(y),
  n_markers_original = ncol(X),
  n_markers_filtered = ncol(X_filtered),
  maf_min = maf_min,
  max_missing = max_missing,
  n_trees = n_trees,
  max_depth = max_depth,
  perm_B = perm_B,
  stringsAsFactors = FALSE
)

write.csv(
  mrf_summary,
  file.path(out_dir, "mrf_summary.csv"),
  row.names = FALSE
)

writeLines(
  paste("DONE", Sys.time()),
  con = file.path(out_dir, "DONE.txt")
)

cat("\n====================================\n")
cat("SMRF sorghum test completed successfully.\n")
cat("Output:", out_dir, "\n")
cat("====================================\n")
