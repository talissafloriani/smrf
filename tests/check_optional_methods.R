# Checks for R/08_optional_methods.R. Run from the repository root:
#   Rscript tests/check_optional_methods.R
for (f in c("01_io_utils.R", "02_preprocess.R", "03_mixed_model.R", "04_tree_core.R",
            "05_mrf_fit.R", "06_feature_importance.R", "08_optional_methods.R")) source(file.path("R", f))

# 1) With default options the optional tree code grows the same trees as the published code
set.seed(7); n <- 150; p <- 60
X <- matrix(sample(c(-1, 0, 1), n * p, TRUE, prob = c(.45, .1, .45)), n, p)
y <- 0.8 * X[, 3] + 0.5 * X[, 10] * X[, 20] + rnorm(n)
set.seed(1); t_pub <- fit_random_forest(X, y, 20, 6)
set.seed(1); t_opt <- fit_random_forest_opt(X, y, 20, 6)
stopifnot(isTRUE(all.equal(calculate_feature_importance(t_pub, p), calculate_feature_importance(t_opt, p))),
          isTRUE(all.equal(predict_forest(t_pub, X[1:20, ]), predict_forest(t_opt, X[1:20, ]))))
cat("Defaults match the published trees: identical feature importance and predictions.\n")
Xs <- sanitize_X(X)
set.seed(1); t_pub <- fit_random_forest(Xs, y, 20, 6)
set.seed(1); t_fast <- fit_random_forest_fast(Xs, y, 20, 6)
stopifnot(isTRUE(all.equal(calculate_feature_importance(t_pub, ncol(Xs)), calculate_feature_importance(t_fast, ncol(Xs)))),
          isTRUE(all.equal(predict_forest(t_pub, Xs[1:20, ]), predict_forest(t_fast, Xs[1:20, ]))))
set.seed(1); w_opt <- fit_random_forest_opt(Xs, y, 10, 6, criterion = "weighted")
set.seed(1); w_fast <- fit_random_forest_fast(Xs, y, 10, 6, criterion = "weighted")
stopifnot(isTRUE(all.equal(calculate_feature_importance(w_opt, ncol(Xs)), calculate_feature_importance(w_fast, ncol(Xs)))))
cat("Fast engine grows the same trees as the published code (and as the weighted option).\n")

# 2) Options run and recover the simulated signal on toy data
set.seed(7); n <- 200; p <- 50
X <- matrix(sample(c(-1, 1), n * p, TRUE), n, p); colnames(X) <- paste0("S1_", 1:p * 1000)
X[, 11] <- ifelse(runif(n) < .9, X[, 10], -X[, 10])  # LD partner of SNP 10
X[, 30] <- 0                                         # constant column, dropped by sanitize_X
y <- 1.0 * X[, 3] + 1.2 * X[, 10] * X[, 20] + rnorm(n)
K <- tcrossprod(scale(X[, -30])) / (p - 1)
set.seed(1); fit <- fit_mixed_random_forest_opt(X, y, K, n_estimators = 30, max_depth = 6, criterion = "weighted")
stopifnot(!"S1_30000" %in% fit$markers, length(fit$markers) == p - 1)
Xrf <- sanitize_X(X)
imp <- list(FI = calculate_feature_importance(fit$trees, ncol(Xrf)),
            MDI = mdi_importance(fit$trees, ncol(Xrf)),
            Perm = permutation_importance(fit$trees, Xrf, fit$residuals),
            CondPerm = permutation_importance(fit$trees, Xrf, fit$residuals, conditional = TRUE))
for (k in names(imp)) cat(k, ":", paste(fit$markers[order(-imp[[k]])][1:4], collapse = " "), "\n")
print(head(cosplit_pairs(fit$trees, fit$markers), 4))
yb <- add_polygenic_background(rnorm(n), K, 0.5, seed = 3)
set.seed(1); fitg <- fit_mixed_random_forest_opt(X, y, gaussian_kernel(X), n_estimators = 10, max_depth = 4)
cat("Optional methods ran without error.\n")
