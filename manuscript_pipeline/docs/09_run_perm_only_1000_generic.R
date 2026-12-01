#!/usr/bin/env Rscript

## =========================================================
## Generic permutation-only runner
## Uses saved mrf_inputs_used.RData from completed SMRF runs
## =========================================================

## Use local R library on cluster
local_lib <- file.path(Sys.getenv("HOME"), "smrf_project", "Rlibs")

if (dir.exists(local_lib)) {
  .libPaths(c(local_lib, .libPaths()))
}

cat("R library paths:\n")
print(.libPaths())

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 4) {
  stop("Usage: Rscript docs/09_run_perm_only_generic.R <rep_id> <project_root> <results_subdir> <scenario_label>")
}

rep_id <- as.integer(args[1])
project_root <- args[2]
results_subdir <- args[3]
scenario_label <- args[4]

out_dir <- file.path(
  project_root,
  "results",
  results_subdir,
  sprintf("rep_%03d", rep_id)
)

inputs_file <- file.path(out_dir, "mrf_inputs_used.RData")
perm_summary_file <- file.path(out_dir, "perm_summary_B1000.csv")

cat("====================================\n")
cat("Permutation-only generic runner\n")
cat("Replicate:", rep_id, "\n")
cat("Scenario label:", scenario_label, "\n")
cat("Results subdir:", results_subdir, "\n")
cat("Project root:", project_root, "\n")
cat("Output dir:", out_dir, "\n")
cat("Inputs file:", inputs_file, "\n")
cat("====================================\n")

if (!dir.exists(out_dir)) {
  stop("Output directory does not exist: ", out_dir)
}

if (!file.exists(inputs_file)) {
  stop("Missing mrf_inputs_used.RData: ", inputs_file)
}

if (file.exists(perm_summary_file)) {
  cat("Permutation already exists for rep ", rep_id, ". Skipping.\n", sep = "")
  quit(save = "no", status = 0)
}

## =========================================================
## Source functions
## =========================================================

function_paths <- c(
  file.path(project_root, "docs", "01_io_utils.R"),
  file.path(project_root, "docs", "02_preprocess.R"),
  file.path(project_root, "docs", "03_mixed_model.R"),
  file.path(project_root, "docs", "04_tree_core_new.R"),
  file.path(project_root, "docs", "05_mrf_fit.R"),
  file.path(project_root, "docs", "06_feature_importance_new.R"),
  file.path(project_root, "docs", "07_permutation_tests.R")
)

for (fp in function_paths) {
  if (!file.exists(fp)) {
    stop("Missing function file: ", fp)
  }
  cat("Sourcing:", fp, "\n")
  source(fp)
}

if (!exists("residual_perm_test")) {
  stop("residual_perm_test() was not found after sourcing functions.")
}

## =========================================================
## Load saved SMRF inputs
## =========================================================

load(inputs_file)

required_objects <- c("X_filtered", "y", "K", "filtered_snp_names", "snp_chr_map")

missing_objects <- required_objects[!vapply(required_objects, exists, logical(1))]

if (length(missing_objects) > 0) {
  stop("Missing objects in mrf_inputs_used.RData: ", paste(missing_objects, collapse = ", "))
}

cat("Loaded saved inputs:\n")
cat("n =", length(y), "\n")
cat("X dimensions:", nrow(X_filtered), "x", ncol(X_filtered), "\n")
cat("K dimensions:", nrow(K), "x", ncol(K), "\n")

if (length(y) != nrow(X_filtered)) {
  stop("length(y) does not match nrow(X_filtered).")
}

if (length(y) != nrow(K)) {
  stop("length(y) does not match nrow(K).")
}

## =========================================================
## Permutation parameters
## Same as rare additive run
## =========================================================

perm_B <- 1000
perm_test_frac <- 0.30
perm_rf_trees <- 50
perm_seed <- 5000 + rep_id
save_plots <- TRUE

cat("Permutation settings:\n")
cat("B:", perm_B, "\n")
cat("test_frac:", perm_test_frac, "\n")
cat("rf_trees:", perm_rf_trees, "\n")
cat("seed:", perm_seed, "\n")

## =========================================================
## Run residual permutation test only
## =========================================================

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
  out_prefix = file.path(out_dir, sprintf("rep_%03d_perm_B1000", rep_id)),
  save_plots = save_plots
)

## =========================================================
## Save permutation outputs
## =========================================================

saveRDS(res, file.path(out_dir, "perm_res_B1000.rds"))

perm_distribution <- data.frame(
  replicate = rep_id,
  scenario = scenario_label,
  B = perm_B,
  permutation = seq_along(res$T_perm),
  T_perm = res$T_perm
)

write.csv(
  perm_distribution,
  file.path(out_dir, "perm_distribution_B1000.csv"),
  row.names = FALSE
)

perm_summary <- data.frame(
  timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
  replicate = rep_id,
  scenario = scenario_label,
  B = perm_B,
  T_obs = res$T_obs,
  p_emp = res$p_emp,
  mse_null = res$mse_null,
  mse_full = res$mse_full,
  delta_mse = res$T_obs,
  n_train = length(res$train_id),
  n_test = length(res$test_id)
)

write.csv(
  perm_summary,
  file.path(out_dir, "perm_summary_B1000.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(train_id = res$train_id),
  file.path(out_dir, "train_id_B1000.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(test_id = res$test_id),
  file.path(out_dir, "test_id_B1000.csv"),
  row.names = FALSE
)

cat("Permutation-only completed for rep", rep_id, "\n")
cat("p_emp:", res$p_emp, "\n")
cat("T_obs:", res$T_obs, "\n")
