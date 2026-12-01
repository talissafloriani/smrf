#!/usr/bin/env Rscript
# Pilot run: one replicate, one scenario, one method variant.
#
# Decides whether the three choices that could force a full rerun change the results:
#   split criterion, Stage 1 kernel, and which
#   SNPs enter the permutation test.
# It also records the extra importance measures, SNP-pair co-split
# scores and run times.
#
# Usage (from the cluster project root, ~/smrf_project):
#   Rscript revision/pilot/run_pilot_replicate.R <scenario> <rep_id> <variant> [project_root]
#
# scenario: a row of revision/pilot/pilot_scenarios.csv
# variant:  baseline  as published (unweighted, VanRaden K)
#           weighted  size-weighted split criterion, VanRaden K
#           gaussian  unweighted, Gaussian kernel in Stage 1
#           both      weighted and Gaussian kernel
# Every variant runs two permutation tests: on all SNPs (as published) and on FI > 0 SNPs only.

user_lib <- "~/smrf_project/Rlibs"
if (dir.exists(path.expand(user_lib))) .libPaths(c(path.expand(user_lib), .libPaths()))
suppressPackageStartupMessages({ library(data.table); library(Matrix) })

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("Usage: run_pilot_replicate.R <scenario> <rep_id> <variant> [project_root]")
scenario <- args[1]; rep_id <- as.integer(args[2]); variant <- args[3]
project_root <- normalizePath(if (length(args) >= 4) args[4] else getwd(), mustWork = FALSE)
stopifnot(variant %in% c("baseline", "weighted", "gaussian", "both"))

repo <- file.path(project_root, "SMRF")  # clone of the SMRF repository on the cluster
for (f in c("01_io_utils.R", "02_preprocess.R", "03_mixed_model.R", "04_tree_core.R",
            "05_mrf_fit.R", "06_feature_importance.R", "07_permutation_tests.R", "08_optional_methods.R")) {
  source(file.path(repo, "R", f))
}

cfg <- { sc <- scenario; d <- fread(file.path(repo, "revision", "pilot", "pilot_scenarios.csv")); d[d$scenario == sc] }
if (nrow(cfg) != 1) stop("Unknown scenario: ", scenario)

out_dir <- file.path(project_root, "results", "pilot", scenario, variant, sprintf("rep_%03d", rep_id))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
if (file.exists(file.path(out_dir, "DONE"))) { cat("Already done\n"); quit(save = "no") }

timer <- list()
tic <- function(k) timer[[k]] <<- proc.time()[["elapsed"]]
toc <- function(k) timer[[k]] <<- proc.time()[["elapsed"]] - timer[[k]]

## ------------------------------------------------------------ inputs
X_all <- readRDS(file.path(project_root, "precomputed", "X_all.rds"))
pheno_file <- file.path(project_root, sprintf(cfg$phenotype_pattern, rep_id))
ph <- fread(pheno_file, header = TRUE)
ph <- data.table(sample_id = norm_ids(ph[[1]]), y = as.numeric(ph[[cfg$phenotype_column]]))
ids <- sort(intersect(ph$sample_id, rownames(X_all)))
X_all <- X_all[ids, , drop = FALSE]
y <- ph[match(ids, sample_id), y]

maf <- compute_maf(X_all)
keep <- !is.na(maf) & maf <= cfg$maf_max   # as in the published maize runners
X <- sanitize_X(X_all[, keep, drop = FALSE])
rm(X_all); invisible(gc())
cat(sprintf("n = %d, SNPs = %d\n", nrow(X), ncol(X)))

if (variant %in% c("gaussian", "both")) {
  kfile <- file.path(project_root, "results", "pilot", scenario, "K_gaussian.rds")
  if (file.exists(kfile)) K <- readRDS(kfile) else {
    tic("time_kernel"); K <- gaussian_kernel(X); toc("time_kernel"); saveRDS(K, kfile)
  }
} else {
  # The published runners labelled the rows of Ames_K.rel with the sorted phenotyped IDs.
  # That is only correct if the file was written for exactly those individuals in that order.
  # When PLINK's companion .rel.id file exists, use it to label rows instead.
  rel <- file.path(project_root, "Ames_Data", "Ames_K.rel")
  id_file <- paste0(rel, ".id")
  if (file.exists(id_file)) {
    rid <- fread(id_file, header = FALSE)
    k_ids <- norm_ids(rid[[ncol(rid)]])
    K <- read_lower_triangle_matrix_ids(rel, k_ids)
    if (!all(ids %in% k_ids)) stop("Some phenotyped individuals are missing from Ames_K.rel.id")
    K <- K[ids, ids]
  } else {
    warning("No Ames_K.rel.id found: labelling K rows with the sorted phenotyped IDs, as in the published runs")
    K <- read_lower_triangle_matrix_ids(rel, ids)
  }
}
K <- as.matrix(Matrix::nearPD((K + t(K)) / 2, corr = FALSE)$mat); diag(K) <- diag(K) + 1e-6

criterion <- if (variant %in% c("weighted", "both")) "weighted" else "unweighted"

## ------------------------------------------------------------ SMRF fit
set.seed(1000 + rep_id)
tic("time_fit")
fit <- fit_mixed_random_forest_opt(X, y, K, n_estimators = cfg$n_trees, max_depth = cfg$max_depth,
                                   criterion = criterion, engine = "fast")
toc("time_fit")
p <- length(fit$markers)

tic("time_importance")
imp <- data.table(
  SNP = fit$markers,
  fi_split = calculate_feature_importance(fit$trees, p),
  mdi = mdi_importance(fit$trees, p),
  perm = permutation_importance(fit$trees, X, fit$residuals),
  perm_cond = permutation_importance(fit$trees, X, fit$residuals, conditional = TRUE)
)
toc("time_importance")
fwrite(imp[fi_split != 0 | mdi != 0 | perm != 0 | perm_cond != 0], file.path(out_dir, "importance_nonzero.csv"))
fwrite(head(as.data.table(cosplit_pairs(fit$trees, fit$markers)), 5000), file.path(out_dir, "cosplit_pairs_top.csv"))

## ------------------------------------------------------------ permutation tests
run_test <- function(Xt, label) {
  k <- paste0("perm_", label); tk <- paste0("time_", k); tic(tk)
  r <- residual_perm_test(y = y, X = Xt, K = K, B = cfg$perm_B, test_frac = 0.3,
                          rf_trees = cfg$perm_trees, seed = 5000 + rep_id,
                          out_prefix = file.path(out_dir, k), save_plots = FALSE)
  toc(tk)
  fwrite(data.table(b = seq_along(r$T_perm), T_perm = r$T_perm), file.path(out_dir, paste0(k, "_null.csv")))
  data.table(test = label, n_snps = ncol(Xt), T_obs = r$T_obs, p_emp = r$p_emp,
             mse_null = r$mse_null, mse_full = r$mse_full)
}
fi_pos <- imp$fi_split > 0
tests <- rbind(
  run_test(X, "all_snps"),
  run_test(X[, fi_pos, drop = FALSE], "fi_positive_snps")
)
fwrite(tests, file.path(out_dir, "perm_tests.csv"))

## ------------------------------------------------------------ summary
fwrite(data.table(scenario = scenario, rep = rep_id, variant = variant, criterion = criterion,
                  kernel = if (variant %in% c("gaussian", "both")) "gaussian" else "vanraden",
                  n = nrow(X), p = p, n_trees = cfg$n_trees, max_depth = cfg$max_depth,
                  sigma_g = fit$sigma_g, sigma_e = fit$sigma_e, n_fi_positive = sum(fi_pos),
                  t(unlist(timer))),
       file.path(out_dir, "run_summary.csv"))
invisible(file.create(file.path(out_dir, "DONE")))
cat("Done:", out_dir, "\n")
