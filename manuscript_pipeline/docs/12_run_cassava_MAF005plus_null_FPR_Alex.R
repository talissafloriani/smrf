## ============================================================
## CASSAVA MAF005plus NULL FPR -- ALEX PROCEDURE
## ============================================================
## Procedure:
## 1) Use one null trait, rep_001, to run B=100 residual permutations.
## 2) Compute alpha=0.05 threshold from T_perm: Tcrit = 95th percentile.
## 3) For each of 100 null traits, compute observed T_obs only.
## 4) FPR = proportion of T_obs >= Tcrit.
## ============================================================

.libPaths(c("~/smrf_project/Rlibs", .libPaths()))

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

root_dir <- "/u/talissa2/smrf_project"

source(file.path(root_dir, "docs/07_permutation_tests.R"))

scenario <- "cassava_MAF005plus_null_no_QTN"

sim_dir <- file.path(root_dir, "cassava_project", "simulation", scenario)
out_dir <- file.path(root_dir, "cassava_project", "results", scenario, "null_FPR_Alex")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

X_file <- file.path(
  root_dir,
  "cassava_project",
  "data",
  "MAF005plus",
  "cassava_genotype_numeric_additive_MAF005plus.rds"
)

K_file <- file.path(
  root_dir,
  "cassava_project",
  "data",
  "MAF005plus",
  "cassava_K_MAF005plus.rds"
)

sample_file <- file.path(
  root_dir,
  "cassava_project",
  "data",
  "MAF005plus",
  "cassava_sample_ids_MAF005plus.txt"
)

stopifnot(file.exists(X_file))
stopifnot(file.exists(K_file))
stopifnot(file.exists(sample_file))

cat("Scenario:", scenario, "\n")
cat("Simulation dir:", sim_dir, "\n")
cat("Output dir:", out_dir, "\n")
cat("X:", X_file, "\n")
cat("K:", K_file, "\n")

X <- readRDS(X_file)
K <- readRDS(K_file)
sample_ids <- readLines(sample_file)
sample_ids <- sample_ids[nzchar(sample_ids)]

if (is.null(rownames(X))) stop("X has no rownames.")
if (is.null(rownames(K))) stop("K has no rownames.")

common_ids <- Reduce(intersect, list(rownames(X), rownames(K), sample_ids))
cat("Common IDs:", length(common_ids), "\n")

X <- X[common_ids, , drop = FALSE]
K <- K[common_ids, common_ids, drop = FALSE]

## Settings matched to permutation framework
B <- 100
alpha <- 0.05
test_frac <- 0.30
rf_trees <- 50
mtry <- NULL
min_node_size <- 1
base_seed <- 860826

read_pheno <- function(rep_id) {
  pheno_file <- file.path(
    sim_dir,
    sprintf("Simulated_Data_Rep%03d_Herit_0.txt", rep_id)
  )

  if (!file.exists(pheno_file)) {
    stop("Missing phenotype file: ", pheno_file)
  }

  ph <- fread(pheno_file)
  if (!all(c("Taxa", "Trait") %in% names(ph))) {
    stop("Phenotype file must have columns Taxa and Trait: ", pheno_file)
  }

  ph <- as.data.frame(ph)
  rownames(ph) <- ph$Taxa

  y <- ph[common_ids, "Trait"]
  y <- as.numeric(y)

  if (any(!is.finite(y))) {
    stop("Non-finite phenotype values in rep ", rep_id)
  }

  return(y)
}

## ------------------------------------------------------------
## Step 1: rep_001 permutations to estimate null threshold
## ------------------------------------------------------------

cat("\n===== STEP 1: permutation threshold from rep_001 =====\n")

y1 <- read_pheno(1)

perm_res <- residual_perm_test(
  y = y1,
  X = X,
  K = K,
  B = B,
  test_frac = test_frac,
  rf_trees = rf_trees,
  mtry = mtry,
  min_node_size = min_node_size,
  seed = base_seed + 1
)

if (is.null(perm_res$T_perm)) {
  stop("residual_perm_test() did not return T_perm.")
}

T_perm <- as.numeric(perm_res$T_perm)

Tcrit <- as.numeric(quantile(T_perm, probs = 1 - alpha, type = 1, na.rm = TRUE))

perm_df <- data.frame(
  perm_id = seq_along(T_perm),
  T_perm = T_perm
)

threshold_df <- data.frame(
  scenario = scenario,
  B = B,
  alpha = alpha,
  Tcrit = Tcrit,
  threshold_quantile = 1 - alpha,
  threshold_type = "quantile_type_1",
  stringsAsFactors = FALSE
)

fwrite(perm_df, file.path(out_dir, "null_perm_distribution_rep001.csv"))
fwrite(threshold_df, file.path(out_dir, "null_perm_threshold_rep001.csv"))

saveRDS(
  list(
    perm_res = perm_res,
    T_perm = T_perm,
    threshold = threshold_df
  ),
  file.path(out_dir, "null_perm_rep001_res.rds")
)

cat("Tcrit alpha=0.05:", Tcrit, "\n")

## ------------------------------------------------------------
## Step 2: observed T across 100 null replicates
## ------------------------------------------------------------

cat("\n===== STEP 2: observed T across 100 null reps =====\n")

obs_list <- vector("list", 100)

for (rep_id in 1:100) {
  cat("Rep", rep_id, "\n")

  y <- read_pheno(rep_id)

  stage1 <- residualize_with_K(
    y = y,
    K = K,
    make_psd = TRUE
  )

  obs <- .compute_T_obs(
    e = stage1$e,
    X = X,
    test_frac = test_frac,
    rf_trees = rf_trees,
    mtry = mtry,
    min_node_size = min_node_size,
    seed = base_seed + 1000 + rep_id
  )

  obs_list[[rep_id]] <- data.frame(
    scenario = scenario,
    rep = rep_id,
    T_obs = as.numeric(obs$T),
    mse_null = as.numeric(obs$mse_null),
    mse_full = as.numeric(obs$mse_full),
    Tcrit = Tcrit,
    significant = as.numeric(obs$T) >= Tcrit,
    stringsAsFactors = FALSE
  )
}

obs_df <- rbindlist(obs_list)

fpr <- mean(obs_df$significant)

summary_df <- data.frame(
  scenario = scenario,
  n_reps = nrow(obs_df),
  B = B,
  alpha = alpha,
  Tcrit = Tcrit,
  n_exceeding = sum(obs_df$significant),
  false_positive_rate = fpr,
  stringsAsFactors = FALSE
)

fwrite(obs_df, file.path(out_dir, "null_observed_T_by_rep.csv"))
fwrite(summary_df, file.path(out_dir, "null_FPR_summary.csv"))

cat("\n===== SUMMARY =====\n")
print(summary_df)

## ------------------------------------------------------------
## Plots
## ------------------------------------------------------------

p1 <- ggplot(perm_df, aes(x = T_perm)) +
  geom_histogram(bins = 30, color = "white") +
  geom_vline(xintercept = Tcrit, linetype = "dashed", linewidth = 0.8) +
  labs(
    x = "Permuted SMRF test statistic",
    y = "Permutation count",
    title = "Cassava null SMRF permutation threshold"
  ) +
  theme_classic(base_size = 12)

ggsave(
  file.path(out_dir, "cassava_null_perm_threshold_hist.pdf"),
  p1,
  width = 6,
  height = 4
)

ggsave(
  file.path(out_dir, "cassava_null_perm_threshold_hist.png"),
  p1,
  width = 6,
  height = 4,
  dpi = 600
)

p2 <- ggplot(obs_df, aes(x = rep, y = T_obs)) +
  geom_point(size = 1.8) +
  geom_hline(yintercept = Tcrit, linetype = "dashed", linewidth = 0.8) +
  labs(
    x = "Null replicate",
    y = "Observed SMRF test statistic",
    title = paste0(
      "Cassava null observed SMRF statistics; FPR = ",
      sprintf("%.2f", fpr)
    )
  ) +
  theme_classic(base_size = 12)

ggsave(
  file.path(out_dir, "cassava_null_observed_T_by_rep.pdf"),
  p2,
  width = 6.5,
  height = 4
)

ggsave(
  file.path(out_dir, "cassava_null_observed_T_by_rep.png"),
  p2,
  width = 6.5,
  height = 4,
  dpi = 600
)

writeLines(paste("DONE", Sys.time()), file.path(out_dir, "DONE.txt"))

cat("\nDone.\n")
cat("Output:", out_dir, "\n")
