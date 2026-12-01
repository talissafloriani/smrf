root_dir <- "/u/talissa2/smrf_project"
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 3) {
  stop("Usage: Rscript 08_run_smrf_cassava_MAF005plus_global_ld_replicate.R <scenario> <rep_id> <ld_label>")
}

scenario <- args[1]
rep_id <- as.integer(args[2])
rep_label <- sprintf("%03d", rep_id)
ld_label <- args[3]

if (!(ld_label %in% c("0p1", "0p3", "0p5", "0p7"))) {
  stop("Invalid LD label: ", ld_label)
}

ld_input_dir <- file.path(
  root_dir,
  "cassava_project",
  "data",
  "global_ld_windows_MAF005plus",
  scenario,
  paste0("r2_", ld_label)
)

X_file <- file.path(
  ld_input_dir,
  paste0(scenario, "_global_ld_r2_", ld_label, "_X.rds")
)

map_file <- file.path(
  ld_input_dir,
  paste0(scenario, "_global_ld_r2_", ld_label, "_map.csv")
)

cat("LD input directory:", ld_input_dir, "\n")
cat("LD X file:", X_file, "\n")
cat("LD map file:", map_file, "\n")

if (!file.exists(X_file)) stop("Missing LD X file: ", X_file)
if (!file.exists(map_file)) stop("Missing LD map file: ", map_file)

if (length(args) < 3) {
  stop("Usage: Rscript 08_run_smrf_cassava_MAF005plus_global_ld_replicate.R <scenario> <rep_id> <ld_label>")
}

if (!(ld_label %in% c("0p1", "0p3", "0p5", "0p7"))) {
  stop("Invalid LD label: ", ld_label)
}

#!/usr/bin/env Rscript

## ============================================================
## 08_run_smrf_cassava_replicate_generic.R
## Generic SMRF runner for cassava simulations
##
## Usage:
##   Rscript docs/08_run_smrf_cassava_replicate_generic.R <scenario> <rep_id>
##
## Valid scenarios:
##   cassava_strong_additive
##   cassava_weak_additive
##   cassava_epistasis
##
## MAF filtering is done internally and QTNs are force-kept.
## ============================================================

.libPaths(c("~/smrf_project/Rlibs", .libPaths()))

suppressPackageStartupMessages({
  library(data.table)
})

args_cli <- commandArgs(trailingOnly = TRUE)

if (length(args_cli) < 2) {
  stop("Usage: Rscript docs/08_run_smrf_cassava_replicate_generic.R <scenario> <rep_id>")
}

scenario <- args_cli[1]
rep_id <- as.integer(args_cli[2])


if (is.na(rep_id)) {
  stop("rep_id must be numeric.")
}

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
## Feature importance helper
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
## Scenario settings
## ============================================================

scenario_table <- data.frame(
  scenario = c(
    "cassava_MAF005plus_matched_strong_additive",
    "cassava_MAF005plus_matched_weak_additive",
    "cassava_MAF005plus_matched_strong_dominance",
    "cassava_MAF005plus_matched_weak_dominance",
    "cassava_MAF005plus_matched_epistasis"
  ),
  h2_label = c("0.99", "0.1", "0.9", "0.1", "0.6"),
  qtn_file = c(
    "Additive_Selected_QTNs.txt",
    "Additive_Selected_QTNs.txt",
    "Dominance_Selected_QTNs.txt",
    "Dominance_Selected_QTNs.txt",
    "Epistatic_Selected_QTNs.txt"
  ),
  stringsAsFactors = FALSE
)

if (!(scenario %in% scenario_table$scenario)) {
  stop("Invalid scenario: ", scenario)
}

sc <- scenario_table[scenario_table$scenario == scenario, ]

h2_label <- sc$h2_label
qtn_file_name <- sc$qtn_file

## ============================================================
## SMRF settings
## ============================================================

n_trees <- 50
max_depth <- 10

## For speed and consistency with maize: run permutations only for rep 1.
run_residual_perm <- rep_id == 1
perm_B <- 100
perm_test_frac <- 0.30
perm_rf_trees <- 100

## Internal marker filter.
## QTNs are force-kept regardless of this threshold.
maf_min <- 0.005
max_missing <- 0.50

set.seed(70000 + rep_id)

out_dir <- file.path(
  root_dir,
  "cassava_project",
  "results",
  "global_ld_MAF005plus",
  scenario,
  paste0("r2_", ld_label),
  paste0("rep_", rep_label)
)

cat("LD output directory:", out_dir, "
")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

if (file.exists(file.path(out_dir, "DONE.txt"))) {
  cat("DONE already exists. Skipping:", out_dir, "\n")
  quit(save = "no", status = 0)
}

cat("====================================\n")
cat("Running SMRF cassava replicate\n")
cat("Scenario:", scenario, "\n")
cat("LD label:", ld_label, "\n")
cat("Rep:", rep_id, "\n")
cat("h2_label:", h2_label, "\n")
cat("Trees:", n_trees, "\n")
cat("Max depth:", max_depth, "\n")
cat("Run permutation:", run_residual_perm, "\n")
cat("perm_B:", ifelse(run_residual_perm, perm_B, 0), "\n")
cat("MAF filter:", maf_min, "\n")
cat("Max missing:", max_missing, "\n")
cat("Output:", out_dir, "\n")
cat("====================================\n")

## ============================================================
## Input files
## ============================================================

geno_file <- X_file

K_file <- file.path(
  project_root,
  "cassava_project/data/MAF005plus/cassava_K_MAF005plus.rds"
)

pheno_file <- file.path(
  project_root,
  "cassava_project/simulation",
  scenario,
  paste0("Simulated_Data_Rep", rep_id, "_Herit_", h2_label, ".txt")
)

qtn_file <- file.path(
  project_root,
  "cassava_project/simulation",
  scenario,
  qtn_file_name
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

## ============================================================
## Load data
## ============================================================

X <- readRDS(geno_file)
K <- readRDS(K_file)
pheno <- fread(pheno_file, data.table = FALSE, check.names = FALSE)
qtn <- fread(qtn_file, data.table = FALSE)

id_col <- colnames(pheno)[1]
y_col <- colnames(pheno)[2]

ids <- pheno[[id_col]]
y <- pheno[[y_col]]
names(y) <- ids

qtn_snps <- unique(qtn$snp)

cat("\nRaw dimensions:\n")
cat("X:", dim(X), "\n")
cat("K:", dim(K), "\n")
cat("Phenotype:", dim(pheno), "\n")

cat("\nQTN table:\n")
print(qtn)

## ============================================================
## Align IDs
## ============================================================

common_ids <- Reduce(intersect, list(rownames(X), rownames(K), ids))

cat("\nID matching:\n")
cat("IDs in X:", nrow(X), "\n")
cat("IDs in K:", nrow(K), "\n")
cat("IDs in phenotype:", length(ids), "\n")
cat("Common IDs:", length(common_ids), "\n")

## Fallback for simplePHENOTYPES files that preserve sample order
## but do not preserve sample IDs in the phenotype first column.
if (length(common_ids) == 0) {
  cat("\nWARNING: No common IDs found among X, K, and phenotype.\n")
  cat("Checking whether phenotype rows match genotype/K dimensions by order...\n")
  
  if (nrow(X) == nrow(K) && length(y) == nrow(X)) {
    cat("Dimensions match. Replacing phenotype IDs with rownames(X) by order.\n")
    
    original_pheno_ids <- ids
    ids <- rownames(X)
    names(y) <- ids
    common_ids <- rownames(X)
    
    write.csv(
      data.frame(
        original_pheno_id = original_pheno_ids,
        assigned_id = ids
      ),
      file.path(out_dir, "phenotype_id_reassignment_by_order.csv"),
      row.names = FALSE
    )
  } else {
    stop("No common IDs among X, K, and phenotype, and dimensions do not match.")
  }
}

X <- X[common_ids, , drop = FALSE]
K <- K[common_ids, common_ids, drop = FALSE]
y <- y[common_ids]

## ============================================================
## Internal marker filtering
## ============================================================

cat("\n===== INTERNAL MARKER FILTERING =====\n")

calc_maf <- function(z) {
  z <- z[!is.na(z)]
  if (length(z) == 0) return(NA_real_)
  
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

qtn_retention <- data.frame(
  snp = qtn_snps,
  in_original_X = qtn_snps %in% colnames(X),
  kept_after_filter = qtn_snps %in% colnames(X)[keep],
  maf = maf[match(qtn_snps, colnames(X))],
  missing_rate = missing_rate[match(qtn_snps, colnames(X))]
)

cat("\nQTN retention check:\n")
print(qtn_retention)

write.csv(
  qtn_retention,
  file.path(out_dir, "qtn_retention_check.csv"),
  row.names = FALSE
)

if (any(!qtn_retention$kept_after_filter)) {
  stop("At least one QTN was not retained after filtering. Stop before SMRF.")
}

X_filtered <- X[, keep, drop = FALSE]

## Mean-impute remaining missing values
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
  qtn_retention,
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
feature_importance_df$scenario <- scenario
feature_importance_df$rep <- rep_id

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
  ],
  scenario = scenario,
  rep = rep_id
)

write.csv(
  qtn_rank,
  file.path(out_dir, "qtn_rank_summary.csv"),
  row.names = FALSE
)

cat("\nQTN rank summary:\n")
print(qtn_rank)

## ============================================================
## Optional residual permutation
## ============================================================

if (isTRUE(run_residual_perm)) {
  
  cat("\n===== PERMUTATION TEST =====\n")
  
  perm_res <- residual_perm_test(
    y = y,
    X = X_filtered,
    K = K,
    B = perm_B,
    test_frac = perm_test_frac,
    rf_trees = perm_rf_trees,
    seed = 80000 + rep_id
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
  cat("\n===== SKIPPING PERMUTATION TEST FOR THIS REPLICATE =====\n")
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
  run_residual_perm = run_residual_perm,
  perm_B = ifelse(run_residual_perm, perm_B, NA_integer_),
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
cat("SMRF cassava replicate completed successfully.\n")
cat("Output:", out_dir, "\n")
cat("====================================\n")
