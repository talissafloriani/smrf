#!/usr/bin/env Rscript

user_lib <- "~/smrf_project/Rlibs"
if (dir.exists(path.expand(user_lib))) {
  .libPaths(c(path.expand(user_lib), .libPaths()))
}

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
})

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 1) {
  stop("Usage: Rscript run_smrf_replicate.R <rep_id> [project_root]")
}

rep_id <- suppressWarnings(as.integer(args[1]))
if (is.na(rep_id) || rep_id < 1) {
  stop("rep_id must be a positive integer")
}

project_root <- if (length(args) >= 2) args[2] else getwd()
project_root <- normalizePath(project_root, winslash = "/", mustWork = FALSE)

cat("Running replicate:", rep_id, "\n")
cat("Project root:", project_root, "\n")

scenario_name <- "scenario_combined"
functions_dir <- file.path(project_root, "docs")
genotype_file <- file.path(project_root, "Ames_Data", "Ames_panel.hmp.txt")
relationship_matrix_file <- file.path(project_root, "Ames_Data", "Ames_K.rel")

phenotype_dir <- file.path(
  project_root,	
  "simulation",
  "new_scenarios",
  "scenario_combined",
   "Phenotypes"
)

#ld_file <- file.path(
 # project_root,
  #"simulation",
  #"good_scenario_AMES_panel",
  #"LD_QTN_ALL_r2_ge_0.1_combined.csv"
#)

results_root <- file.path(project_root, "results", scenario_name)
out_dir <- file.path(results_root, sprintf("rep_%03d", rep_id))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

phenotype_candidates <- list.files(
  phenotype_dir,
  pattern = paste0("^Simulated_Data_+Rep", rep_id, "_Herit_.*\\.txt$"),
  full.names = TRUE
)

if (length(phenotype_candidates) == 0) {
  stop(
    "No phenotype file found for replicate ", rep_id,
    " in directory: ", phenotype_dir,
    "\nExpected pattern: Simulated_Data_+Rep", rep_id, "_Herit_*.txt",
    "\nFiles available:\n",
    paste(head(list.files(phenotype_dir), 20), collapse = "\n")
  )
}

if (length(phenotype_candidates) > 1) {
  print(phenotype_candidates)
  stop("More than one phenotype file found for replicate ", rep_id)
}

phenotype_file <- phenotype_candidates[1]

cat("Phenotype file:", phenotype_file, "\n")
cat("Functions dir:", functions_dir, "\n")
cat("Output dir:", out_dir, "\n")

# for ld option
use_ld_filter   <- FALSE
ld_r2_threshold <- 0.1

qtn_id_raw <- c("S5_191076624", "S9_146152719")


required_files <- c(
  genotype_file,
  relationship_matrix_file,
  phenotype_file
)

#if (isTRUE(use_ld_filter)) {
 # required_files <- c(required_files, ld_file)
#}

missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files) > 0) {
  stop("Missing required input file(s):\n", paste(missing_files, collapse = "\n"))
}

if (!dir.exists(functions_dir)) {
  stop("Functions directory does not exist: ", functions_dir)
}

function_files <- c(
  "01_io_utils.R",
  "02_preprocess.R",
  "03_mixed_model.R",
  "04_tree_core_new.R",
  "05_mrf_fit.R",
  "06_feature_importance_new.R",
  "07_permutation_tests.R"
)

function_paths <- file.path(functions_dir, function_files)
missing_function_files <- function_paths[!file.exists(function_paths)]

if (length(missing_function_files) > 0) {
  stop(
    "Missing function file(s) in docs/:\n",
    paste(missing_function_files, collapse = "\n")
  )
}

for (fp in function_paths) {
  cat("Sourcing:", fp, "\n")
  source(fp)
}

if (!exists("fit_mixed_random_forest")) {
  stop("fit_mixed_random_forest() was not found after sourcing function files")
}

if (!exists("residual_perm_test")) {
  warning("residual_perm_test() was not found after sourcing function files")
}
## =========================================================
## OPTIONS
## =========================================================

## HapMap columns
snp_col   <- "rs#"
chrom_col <- "chrom"

## MAF filter
use_maf_filter <- TRUE
maf_threshold  <- 0.04
max_snps       <- Inf

## Seeds: deterministic by replicate
seed      <- 1000 + rep_id
perm_seed <- 5000 + rep_id

## residual permutation test params
run_residual_perm <- (rep_id == 1)
perm_B            <- 100
perm_test_frac    <- 0.30
perm_rf_trees     <- 50
save_plots        <- TRUE

## SMRF fit params
n_estimators <- 50
max_depth    <- 10

## =========================================================
## CHECK INPUTS
## =========================================================
required_files <- c(
  relationship_matrix_file,
  phenotype_file,
  file.path(project_root, "precomputed", "X_all.rds"),
  file.path(project_root, "precomputed", "snp_chr_map.rds"),
  file.path(project_root, "precomputed", "sample_ids_geno.rds")
)

#if (isTRUE(use_ld_filter)) {
 # required_files <- c(required_files, ld_file)
#}

missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files) > 0) {
  stop("Missing required input file(s):\n", paste(missing_files, collapse = "\n"))
}

if (!dir.exists(functions_dir)) {
  stop("Functions directory does not exist: ", functions_dir)
}

#if (isTRUE(use_ld_filter) && !file.exists(ld_file)) {
 # stop("LD filter requested but LD file does not exist: ", ld_file)
#}

## =========================================================
## OPTIONAL: SOURCE YOUR FUNCTION FILES HERE
## Make sure these define fit_mixed_random_forest() and
## residual_perm_test() if they are not already in the environment
## =========================================================

# Example:
# source(file.path(project_root, "R", "01_io_utils.R"))
# source(file.path(project_root, "R", "02_preprocess.R"))
# source(file.path(project_root, "R", "03_mixed_model.R"))
# source(file.path(project_root, "R", "04_tree_functions.R"))
# source(file.path(project_root, "R", "05_forest_functions.R"))
# source(file.path(project_root, "R", "06_importance.R"))
# source(file.path(project_root, "R", "07_permutation.R"))

## =========================================================
## HELPERS
## =========================================================

norm_ids <- function(x) {
  x <- as.character(x)
  x <- gsub('[\r\n"]', "", x)
  x <- trimws(x)
  x <- gsub(":", ".", x)
  x
}

report_X <- function(tag, X) {
  cat(sprintf("[%s] n=%d  p=%d\n", tag, nrow(X), ncol(X)))
  if (ncol(X) > 0) cat("  Example SNP IDs:", paste(head(colnames(X), 5), collapse = ", "), "\n")
}

iupac_het <- list(
  R = c("A","G"), Y = c("C","T"), S = c("G","C"),
  W = c("A","T"), K = c("G","T"), M = c("A","C")
)

infer_alleles_from_calls <- function(colj) {
  colj <- toupper(trimws(as.character(colj)))
  colj[colj %in% c("", "N", "NA", ".", "-", "--")] <- NA_character_
  
  nuc <- colj[colj %in% c("A","C","G","T")]
  if (length(nuc) == 0) return(c(NA_character_, NA_character_))
  
  tab <- sort(table(nuc), decreasing = TRUE)
  alle <- names(tab)
  
  if (length(alle) < 2) return(c(NA_character_, NA_character_))
  c(alle[1], alle[2])
}

convert_hapmap_calls_to_101 <- function(X_all_raw) {
  missing_codes <- c("", "N", "NN", "NA", ".", "./.", "-", "--")
  
  n_samples <- nrow(X_all_raw)
  n_snps    <- ncol(X_all_raw)
  X <- matrix(NA_integer_, n_samples, n_snps)
  
  for (j in seq_len(n_snps)) {
    colj <- toupper(trimws(as.character(X_all_raw[, j])))
    colj[colj %in% missing_codes] <- NA_character_
    
    alle2 <- infer_alleles_from_calls(colj)
    a1 <- alle2[1]
    a2 <- alle2[2]
    if (is.na(a1) || is.na(a2)) next
    
    xj <- rep(NA_integer_, length(colj))
    xj[colj == a1] <-  1L
    xj[colj == a2] <- -1L
    
    for (code in names(iupac_het)) {
      if (setequal(iupac_het[[code]], c(a1, a2))) {
        xj[colj == code] <- 0L
      }
    }
    
    X[, j] <- xj
  }
  
  X
}

read_lower_triangle_matrix_ids <- function(file_path, ids) {
  n <- length(ids)
  expected <- n * (n + 1) / 2
  vals <- tryCatch(scan(file_path, what = numeric(), quiet = TRUE),
                   error = function(e) numeric(0))
  
  if (length(vals) == expected) {
    mat <- matrix(0, n, n)
    idx <- 1L
    for (i in seq_len(n)) {
      mat[i, 1:i] <- vals[idx:(idx + i - 1L)]
      idx <- idx + i
    }
  } else {
    raw_lines <- readLines(file_path, warn = FALSE)
    keep <- nzchar(trimws(raw_lines)) & !grepl("^\\s*(#|//)", raw_lines)
    lines <- raw_lines[keep]
    if (length(lines) < n) stop(sprintf("K file has %d useful lines; need %d.", length(lines), n))
    
    mat <- matrix(0, n, n)
    for (i in seq_len(n)) {
      nums <- scan(text = lines[i], what = numeric(), quiet = TRUE)
      if (length(nums) == 0) stop(sprintf("Line %d has no numbers.", i))
      if (length(nums) > i) nums <- nums[1:i]
      mat[i, 1:length(nums)] <- nums
    }
  }
  
  rownames(mat) <- colnames(mat) <- ids
  mat <- (mat + t(mat)) - diag(diag(mat))
  mat
}

compute_maf <- function(X) {
  nAA <- colSums(X ==  1L, na.rm = TRUE)
  nAB <- colSums(X ==  0L, na.rm = TRUE)
  nBB <- colSums(X == -1L, na.rm = TRUE)
  n_called <- nAA + nAB + nBB
  p1 <- (2 * nAA + nAB) / (2 * pmax(n_called, 1L))
  maf <- pmin(p1, 1 - p1)
  maf[n_called == 0] <- NA_real_
  maf
}

sanitize_X <- function(X) {
  X <- as.matrix(X)
  storage.mode(X) <- "double"
  X[!is.finite(X)] <- 0
  if (ncol(X) == 0) return(X)
  
  zv <- apply(X, 2, function(v) {
    v2 <- v[is.finite(v)]
    length(v2) == 0 || sd(v2) == 0
  })
  
  if (all(zv)) {
    stop("sanitize_X(): all SNP columns have zero variance or no finite values. ",
         "Conversion likely produced all NA/constant columns.")
  }
  
  if (any(zv)) X <- X[, !zv, drop = FALSE]
  
  X <- scale(X, center = TRUE, scale = FALSE)
  X[!is.finite(X)] <- 0
  X
}

read_pheno <- function(path, fam_col = 6L) {
  if (grepl("\\.fam$", path, ignore.case = TRUE)) {
    fam <- fread(path, header = FALSE)
    data.table(sample_id = fam[[1]], y = as.numeric(fam[[fam_col]]))
  } else {
    ph <- fread(path, sep = "\t", header = TRUE)
    data.table(sample_id = ph[[1]], y = as.numeric(ph[[2]]))
  }
}

tree_feature_indices <- function(node) {
  if (is.null(node$feature_index)) return(integer(0))
  c(node$feature_index,
    tree_feature_indices(node$left),
    tree_feature_indices(node$right))
}

#compute_feature_importance_simple computes split-frequency importance across trees
#It counts feature occurrences in internal split nodes and averages by the number of trees


compute_feature_importance_simple <- function(trees, n_features) {
  imp <- numeric(n_features)
  for (tr in trees) {
    idxs <- tree_feature_indices(tr)
    idxs <- idxs[idxs >= 1L & idxs <= n_features]
    if (length(idxs)) imp[idxs] <- imp[idxs] + 1
  }
  imp / length(trees)
}

## =========================================================
## LOAD GENOTYPE
## =========================================================

cat("Loading precomputed genotype...\n")

x_all_file <- file.path(project_root, "precomputed", "X_all.rds")
snp_chr_map_file <- file.path(project_root, "precomputed", "snp_chr_map.rds")
sample_ids_file <- file.path(project_root, "precomputed", "sample_ids_geno.rds")

precomputed_files <- c(x_all_file, snp_chr_map_file, sample_ids_file)
missing_precomputed <- precomputed_files[!file.exists(precomputed_files)]

if (length(missing_precomputed) > 0) {
  stop(
    "Missing precomputed file(s):\n",
    paste(missing_precomputed, collapse = "\n")
  )
}

X_all <- readRDS(x_all_file)
snp_chr_map <- readRDS(snp_chr_map_file)
sample_ids_geno <- readRDS(sample_ids_file)

report_X("Loaded precomputed X_all", X_all)
cat("Loaded", length(sample_ids_geno), "genotype sample IDs\n")
## =========================================================
## LOAD PHENOTYPE
## =========================================================

phen_dt <- read_pheno(phenotype_file, fam_col = 6L)
phen_dt$sample_id <- norm_ids(phen_dt$sample_id)

common_ids <- sort(intersect(phen_dt$sample_id, rownames(X_all)))
if (length(common_ids) == 0) {
  stop("No overlap between phenotype and genotype sample IDs")
}

X_all <- X_all[common_ids, , drop = FALSE]
y <- phen_dt[match(common_ids, phen_dt$sample_id), y]
names(y) <- rownames(X_all)

report_X("After align", X_all)

## =========================================================
## LOAD K
## =========================================================

cat("Reading kinship (K)...\n")
K <- read_lower_triangle_matrix_ids(relationship_matrix_file, common_ids)
K <- K[common_ids, common_ids, drop = FALSE]
K <- (K + t(K)) / 2

cat("Fixing K using nearPD...\n")
K <- as.matrix(Matrix::nearPD(K, corr = FALSE)$mat)
diag(K) <- diag(K) + 1e-6
K <- (K + t(K)) / 2
storage.mode(K) <- "double"

cat("K eigenvalue summary after nearPD:\n")
eK <- eigen(K, symmetric = TRUE, only.values = TRUE)$values
print(summary(eK))
cat("min eigen:", min(eK), "\n")

## =========================================================
## LD FILTER
## =========================================================

#if (isTRUE(use_ld_filter)) {
  #cat("Applying LD filter using file:", ld_file, "\n")
  
  #ld <- read.csv(ld_file, header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
  #needed_cols <- c("Locus1", "Position1", "Locus2", "Position2", "R.2")
  #if (!all(needed_cols %in% names(ld))) {
  #  stop("LD file missing columns: ", paste(setdiff(needed_cols, names(ld)), collapse = ", "))
 # }
  
 # ld_sub <- ld[ld[["R.2"]] >= ld_r2_threshold, , drop = FALSE]
 # if (nrow(ld_sub) == 0) {
   # warning("LD filter: no SNP pairs with R² >= ", ld_r2_threshold, ". Skipping LD filter.")
  #} else {
    #make_snp_id <- function(chr, pos) paste0("S", chr, "_", pos)
    
    #snps_ld_raw <- unique(c(
      #make_snp_id(ld_sub$Locus1, ld_sub$Position1),
     # make_snp_id(ld_sub$Locus2, ld_sub$Position2)
    #))
    
    #qtn_id <- make.names(qtn_id_raw, unique = TRUE)
    #snps_ld <- make.names(union(snps_ld_raw, qtn_id), unique = TRUE)
    
   # keep_cols <- colnames(X_all) %in% snps_ld
    #cat("LD filter kept", sum(keep_cols), "SNPs out of", ncol(X_all), "\n")
    
    #if (sum(keep_cols) < 10) {
    #  warning("LD filter kept <10 SNPs; skipping LD filter and keeping all SNPs.")
   # } else {
   #   X_all <- X_all[, keep_cols, drop = FALSE]
  #  }
 # }
  
 # report_X("After LD", X_all)
#}

## =========================================================
## MAF FILTER
## =========================================================

cat("Computing MAF...\n")
maf_values <- compute_maf(X_all)
print(summary(maf_values))
cat("#MAF NA:", sum(is.na(maf_values)), "\n")

if (isTRUE(use_maf_filter)) {
  keep_snps <- !is.na(maf_values) & maf_values <= maf_threshold
  cat("#SNPs maf<=threshold:", sum(keep_snps), "\n")
  X_filtered <- X_all[, keep_snps, drop = FALSE]
  
  if (ncol(X_filtered) == 0) {
    warning("MAF filter removed all SNPs; skipping MAF filter and keeping all SNPs.")
    X_filtered <- X_all
  }
} else {
  X_filtered <- X_all
}

report_X("After MAF", X_filtered)

if (is.finite(max_snps) && ncol(X_filtered) > max_snps) {
  set.seed(seed)
  pick <- sample.int(ncol(X_filtered), max_snps)
  X_filtered <- X_filtered[, pick, drop = FALSE]
}

## =========================================================
## SANITIZE
## =========================================================

X_filtered <- sanitize_X(X_filtered)
report_X("After sanitize", X_filtered)

## =========================================================
## FINAL ALIGNMENT GUARDS
## =========================================================

y <- as.numeric(y)
stopifnot(
  identical(rownames(X_filtered), rownames(K)),
  identical(rownames(K), colnames(K)),
  length(y) == nrow(K),
  length(y) == nrow(X_filtered),
  ncol(X_filtered) > 0
)

## =========================================================
## RUN SMRF
## Requires fit_mixed_random_forest() to be available
## =========================================================

if (!exists("fit_mixed_random_forest")) {
  stop("fit_mixed_random_forest() not found. Source your SMRF function files before running.")
}

cat("Fitting SMRF...\n")
set.seed(seed)

fit_result <- fit_mixed_random_forest(
  X = X_filtered,
  y = y,
  K = K,
  n_estimators = n_estimators,
  max_depth = max_depth
)

## =========================================================
## FEATURE IMPORTANCE
## =========================================================

cat("Computing feature importance...\n")

fi <- compute_feature_importance_simple(
  trees = fit_result$trees,
  n_features = ncol(X_filtered)
)

filtered_snp_names <- colnames(X_filtered)
snp_chr <- setNames(snp_chr_map[filtered_snp_names], filtered_snp_names)

feature_importance_df <- data.frame(
  SNP        = filtered_snp_names,
  Importance = as.numeric(fi),
  Chromosome = unname(snp_chr),
  stringsAsFactors = FALSE
)

feature_importance_df <- feature_importance_df[order(-feature_importance_df$Importance), ]
feature_importance_df$Rank <- seq_len(nrow(feature_importance_df))
feature_importance_df$Replicate <- rep_id
feature_importance_df$Scenario <- scenario_name

fwrite(
  feature_importance_df,
 file = file.path(out_dir, "feature_importance.csv"),
  quote = FALSE
)

cat("Saved feature importance file\n")
print(head(feature_importance_df, 10))

## =========================================================
## SAVE BASIC MRF INPUT OBJECTS
## =========================================================

save(
  X_filtered, y, K, filtered_snp_names, snp_chr_map,
  file = file.path(out_dir, "mrf_inputs_used.RData")
)

## =========================================================
## RUN RESIDUAL PERM TEST
## Requires residual_perm_test() to be available
## =========================================================

res <- NULL

if (isTRUE(run_residual_perm)) {
  if (!exists("residual_perm_test")) {
    stop("run_residual_perm=TRUE but residual_perm_test() not found.")
  }
  
  cat("Running residual permutation test...\n")
  
  res <- residual_perm_test(
    y = y,
    X = X_filtered,
    K = K,
    B = perm_B,
    test_frac = perm_test_frac,
    rf_trees = perm_rf_trees,
    mtry = NULL,
    min_node_size = 1,
    seed = perm_seed,
    loco_mask = NULL,
    out_prefix = file.path(out_dir, sprintf("rep_%03d_perm", rep_id)),
    save_plots = save_plots
  )
}

## =========================================================
## SAVE SUMMARIES
## =========================================================

timestamp_now <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")

mrf_summary <- data.frame(
  timestamp = timestamp_now,
  replicate = rep_id,
  scenario = scenario_name,
  phenotype_file = phenotype_file,
  genotype_file = genotype_file,
  relationship_matrix_file = relationship_matrix_file,
  ld_file = if (isTRUE(use_ld_filter)) ld_file else NA_character_,
  n = nrow(X_filtered),
  p = ncol(X_filtered),
  n_estimators = n_estimators,
  max_depth = max_depth,
  seed = seed,
  perm_seed = perm_seed,
  use_ld_filter = use_ld_filter,
  ld_r2_threshold = ld_r2_threshold,
  use_maf_filter = use_maf_filter,
  maf_threshold = maf_threshold,
  run_residual_perm = run_residual_perm,
  perm_B = if (isTRUE(run_residual_perm)) perm_B else NA_integer_,
  perm_test_frac = if (isTRUE(run_residual_perm)) perm_test_frac else NA_real_,
  perm_rf_trees = if (isTRUE(run_residual_perm)) perm_rf_trees else NA_integer_,
  stringsAsFactors = FALSE
)

fwrite(mrf_summary, file = file.path(out_dir, "mrf_summary.csv"))

if (!is.null(res)) {
  run_summary <- data.frame(
    timestamp = timestamp_now,
    replicate = rep_id,
    scenario = scenario_name,
    B = length(res$T_perm),
    T_obs = res$T_obs,
    p_emp = res$p_emp,
    mse_null = res$mse_null,
    mse_full = res$mse_full,
    delta_mse = res$mse_null - res$mse_full,
    n_train = length(res$train_id),
    n_test = length(res$test_id),
    stringsAsFactors = FALSE
  )
  
  fwrite(run_summary, file = file.path(out_dir, "perm_summary.csv"))
  
  perm_df <- data.frame(
    b = seq_along(res$T_perm),
    T_perm = as.numeric(res$T_perm)
  )
  fwrite(perm_df, file = file.path(out_dir, "perm_distribution.csv"))
  
  fwrite(
    data.frame(train_id = res$train_id),
    file = file.path(out_dir, "train_id.csv")
  )
  
  fwrite(
    data.frame(test_id = res$test_id),
    file = file.path(out_dir, "test_id.csv")
  )
  
  saveRDS(res, file = file.path(out_dir, "perm_res.rds"))
}

## =========================================================
## WRITE DONE FLAG
## =========================================================

done_file <- file.path(out_dir, "DONE.txt")
writeLines(
  c(
    paste("Replicate:", rep_id),
    paste("Scenario:", scenario_name),
    paste("Completed:", timestamp_now)
  ),
  con = done_file
)

cat("Run finished successfully\n")
cat("DONE flag written to:", done_file, "\n")
