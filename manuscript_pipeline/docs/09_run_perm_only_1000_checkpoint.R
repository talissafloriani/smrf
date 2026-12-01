#!/usr/bin/env Rscript

## =========================================================
## Generic permutation-only runner with checkpointing
## B = 1000, saved in chunks
## Fixed train/test split across all chunks
## =========================================================

local_lib <- file.path(Sys.getenv("HOME"), "smrf_project", "Rlibs")

if (dir.exists(local_lib)) {
  .libPaths(c(local_lib, .libPaths()))
}

cat("R library paths:\n")
print(.libPaths())

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 4) {
  stop("Usage: Rscript docs/09_run_perm_only_1000_checkpoint.R <rep_id> <project_root> <results_subdir> <scenario_label>")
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

perm_B <- 1000
chunk_B <- 50
perm_test_frac <- 0.30
perm_rf_trees <- 500
perm_seed <- 9000 + rep_id
save_plots <- TRUE

checkpoint_file <- file.path(out_dir, "perm_checkpoint_B1000.rds")
perm_summary_file <- file.path(out_dir, "perm_summary_B1000.csv")
perm_res_file <- file.path(out_dir, "perm_res_B1000.rds")
perm_distribution_file <- file.path(out_dir, "perm_distribution_B1000.csv")
train_id_file <- file.path(out_dir, "train_id_B1000.csv")
test_id_file <- file.path(out_dir, "test_id_B1000.csv")

cat("====================================\n")
cat("Permutation-only checkpoint runner\n")
cat("Replicate:", rep_id, "\n")
cat("Scenario label:", scenario_label, "\n")
cat("Results subdir:", results_subdir, "\n")
cat("Project root:", project_root, "\n")
cat("Output dir:", out_dir, "\n")
cat("Inputs file:", inputs_file, "\n")
cat("B total:", perm_B, "\n")
cat("Chunk size:", chunk_B, "\n")
cat("Checkpoint file:", checkpoint_file, "\n")
cat("====================================\n")

if (!dir.exists(out_dir)) {
  stop("Output directory does not exist: ", out_dir)
}

if (!file.exists(inputs_file)) {
  stop("Missing mrf_inputs_used.RData: ", inputs_file)
}

if (file.exists(perm_summary_file) && file.exists(perm_res_file) && file.exists(perm_distribution_file)) {
  cat("Final B1000 permutation outputs already exist for rep ", rep_id, ". Skipping.\n", sep = "")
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

## =========================================================
## Load saved SMRF inputs
## =========================================================

cat("Loading inputs:", inputs_file, "\n")
load(inputs_file)

needed_objects <- c("y", "X_filtered", "K")
missing_objects <- needed_objects[!vapply(needed_objects, exists, logical(1))]
if (length(missing_objects) > 0) {
  stop("Missing objects in mrf_inputs_used.RData: ", paste(missing_objects, collapse = ", "))
}

cat("Loaded objects OK\n")
cat("n:", length(y), "\n")
cat("p:", ncol(X_filtered), "\n")
cat("seed:", perm_seed, "\n")

stopifnot(length(y) == nrow(X_filtered), length(y) == nrow(K))

## =========================================================
## Stage 1: residualize once
## =========================================================

cat("Residualizing with K once...\n")
stage1 <- residualize_with_K(y, K, loco_mask = NULL, make_psd = TRUE)
e <- stage1$e

## =========================================================
## Resume checkpoint or initialize fixed observed split
## =========================================================

if (file.exists(checkpoint_file)) {
  cat("Existing checkpoint found. Loading:\n")
  cat(checkpoint_file, "\n")
  checkpoint <- readRDS(checkpoint_file)
  
  T_perm_all <- checkpoint$T_perm
  T_obs_ref <- checkpoint$T_obs
  p_emp_current <- checkpoint$p_emp
  mse_null_ref <- checkpoint$mse_null
  mse_full_ref <- checkpoint$mse_full
  train_id_ref <- checkpoint$train_id
  test_id_ref <- checkpoint$test_id
  completed_B <- length(T_perm_all)
  
  cat("Resuming from completed permutations:", completed_B, "\n")
  cat("Reference T_obs:", T_obs_ref, "\n")
  cat("Reference n_train:", length(train_id_ref), "\n")
  cat("Reference n_test:", length(test_id_ref), "\n")
  
} else {
  cat("No checkpoint found. Computing fixed observed split once.\n")
  
  obs <- .compute_T_obs(
    e = e,
    X = X_filtered,
    test_frac = perm_test_frac,
    rf_trees = perm_rf_trees,
    mtry = NULL,
    min_node_size = 1,
    seed = perm_seed,
    fixed_test_id = NULL
  )
  
  T_perm_all <- numeric(0)
  T_obs_ref <- obs$T
  p_emp_current <- NA_real_
  mse_null_ref <- obs$mse_null
  mse_full_ref <- obs$mse_full
  train_id_ref <- obs$train_id
  test_id_ref <- obs$test_id
  completed_B <- 0
  
  checkpoint <- list(
    timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    replicate = rep_id,
    scenario = scenario_label,
    B_target = perm_B,
    B_completed = completed_B,
    chunk_B = chunk_B,
    T_obs = T_obs_ref,
    T_perm = T_perm_all,
    p_emp = p_emp_current,
    mse_null = mse_null_ref,
    mse_full = mse_full_ref,
    train_id = train_id_ref,
    test_id = test_id_ref
  )
  
  saveRDS(checkpoint, checkpoint_file)
  
  cat("Initial checkpoint saved:", checkpoint_file, "\n")
  cat("Fixed T_obs:", T_obs_ref, "\n")
  cat("Fixed n_train:", length(train_id_ref), "\n")
  cat("Fixed n_test:", length(test_id_ref), "\n")
}

## =========================================================
## Run chunks using same fixed test_id/T_obs
## =========================================================

while (completed_B < perm_B) {
  remaining_B <- perm_B - completed_B
  this_B <- min(chunk_B, remaining_B)
  chunk_id <- floor(completed_B / chunk_B) + 1
  
  cat("------------------------------------\n")
  cat("Starting chunk:", chunk_id, "\n")
  cat("Permutations already completed:", completed_B, "\n")
  cat("Permutations in this chunk:", this_B, "\n")
  cat("Time:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
  cat("------------------------------------\n")
  
  T_chunk <- numeric(this_B)
  
  for (i in seq_len(this_B)) {
    b_global <- completed_B + i
    
    ## Deterministic permutation seed per global permutation number.
    set.seed(perm_seed + 100000 + b_global)
    e_perm <- sample(e, replace = FALSE)
    
    perm_obs <- .compute_T_obs(
      e = e_perm,
      X = X_filtered,
      test_frac = perm_test_frac,
      rf_trees = perm_rf_trees,
      mtry = NULL,
      min_node_size = 1,
      seed = perm_seed + b_global,
      fixed_test_id = test_id_ref
    )
    
    T_chunk[i] <- perm_obs$T
    
    cat("Permutation", b_global, "of", perm_B, 
        "| T_perm:", signif(T_chunk[i], 4),
        "| Time:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
  }
  
  T_perm_all <- c(T_perm_all, T_chunk)
  completed_B <- length(T_perm_all)
  p_emp_current <- (sum(T_perm_all >= T_obs_ref) + 1) / (completed_B + 1)
  
  checkpoint <- list(
    timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    replicate = rep_id,
    scenario = scenario_label,
    B_target = perm_B,
    B_completed = completed_B,
    chunk_B = chunk_B,
    T_obs = T_obs_ref,
    T_perm = T_perm_all,
    p_emp = p_emp_current,
    mse_null = mse_null_ref,
    mse_full = mse_full_ref,
    train_id = train_id_ref,
    test_id = test_id_ref
  )
  
  saveRDS(checkpoint, checkpoint_file)
  
  cat("Checkpoint saved:", checkpoint_file, "\n")
  cat("Completed:", completed_B, "of", perm_B, "\n")
  cat("Progress:", round(100 * completed_B / perm_B, 2), "%\n")
  cat("Current p_emp:", p_emp_current, "\n")
}

## =========================================================
## Save final B1000 outputs
## =========================================================

res_final <- list(
  T_obs = T_obs_ref,
  T_perm = T_perm_all,
  p_emp = (sum(T_perm_all >= T_obs_ref) + 1) / (length(T_perm_all) + 1),
  mse_null = mse_null_ref,
  mse_full = mse_full_ref,
  train_id = train_id_ref,
  test_id = test_id_ref,
  beta_hat = stage1$beta_hat,
  g_hat = stage1$g_hat
)

saveRDS(res_final, perm_res_file)

perm_distribution <- data.frame(
  replicate = rep_id,
  scenario = scenario_label,
  B = perm_B,
  permutation = seq_along(T_perm_all),
  T_perm = T_perm_all
)

write.csv(
  perm_distribution,
  perm_distribution_file,
  row.names = FALSE
)

perm_summary <- data.frame(
  timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
  replicate = rep_id,
  scenario = scenario_label,
  B = perm_B,
  T_obs = res_final$T_obs,
  p_emp = res_final$p_emp,
  mse_null = res_final$mse_null,
  mse_full = res_final$mse_full,
  delta_mse = res_final$T_obs,
  n_train = length(res_final$train_id),
  n_test = length(res_final$test_id)
)

write.csv(
  perm_summary,
  perm_summary_file,
  row.names = FALSE
)

write.csv(
  data.frame(train_id = res_final$train_id),
  train_id_file,
  row.names = FALSE
)

write.csv(
  data.frame(test_id = res_final$test_id),
  test_id_file,
  row.names = FALSE
)

png(file.path(out_dir, sprintf("rep_%03d_perm_B1000_hist.png", rep_id)), width = 1600, height = 1200, res = 180)
hist(T_perm_all, breaks = 40, main = sprintf("B1000 permutation distribution - rep %03d", rep_id),
     xlab = "T_perm")
abline(v = T_obs_ref, lwd = 3, lty = 2)
dev.off()

png(file.path(out_dir, sprintf("rep_%03d_perm_B1000_ecdf.png", rep_id)), width = 1600, height = 1200, res = 180)
plot(ecdf(T_perm_all), main = sprintf("B1000 permutation ECDF - rep %03d", rep_id),
     xlab = "T_perm", ylab = "ECDF")
abline(v = T_obs_ref, lwd = 3, lty = 2)
dev.off()

cat("====================================\n")
cat("B1000 checkpoint permutation completed for rep", rep_id, "\n")
cat("Final B:", length(T_perm_all), "\n")
cat("Final p_emp:", res_final$p_emp, "\n")
cat("T_obs:", res_final$T_obs, "\n")
cat("Saved:", perm_res_file, "\n")
cat("Saved:", perm_distribution_file, "\n")
cat("Saved:", perm_summary_file, "\n")
cat("====================================\n")
