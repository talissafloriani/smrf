#---residual_perm_test.R---

#This script implements a residual permutation test for a two-stage relatedness-adjusted Random Forest
#Stage 1 fits an intercept-only LMM using a kinship matrix to obtain BLUP-adjusted residuals
#Stage 2 fits a Random Forest on residuals and evaluates predictive gain on a held-out test split
#The permutation null is constructed by permuting the full residual vector and refitting the RF on the same split

suppressPackageStartupMessages({
  library(rrBLUP)
  library(ranger)
  library(ggplot2)
  library(Matrix)   #for nearPD
})

#make_psd_nearPD enforces positive semi-definiteness of a kinship matrix using nearPD and adds a small ridge to the diagonal
#This is required by rrBLUP and improves numerical stability when K is nearly singular

make_psd_nearPD <- function(K, ridge = 1e-6) {
  K <- as.matrix(K)
  K <- (K + t(K)) / 2
  K <- as.matrix(Matrix::nearPD(K, corr = FALSE)$mat)
  diag(K) <- diag(K) + ridge
  K
}

#residualize_with_K fits an intercept-only LMM and returns BLUP-adjusted residuals for downstream prediction testing
#Optionally subsets individuals using loco_mask and applies the same subset to y and K
#If make_psd is TRUE it forces K to be PSD to satisfy rrBLUP requirements
#It returns conditional residuals e_hat the BLUP polygenic effects g_hat the intercept beta_hat and variance estimates Vu and Ve

residualize_with_K <- function(y, K, loco_mask = NULL, make_psd = TRUE) {
  stopifnot(length(y) == nrow(K), nrow(K) == ncol(K))
  
  if (!is.null(loco_mask)) {
    K <- K[loco_mask, loco_mask, drop = FALSE]
    y <- y[loco_mask]
  }
  
  #rrBLUP requires K PSD
  if (isTRUE(make_psd)) {
    K <- make_psd_nearPD(K, ridge = 1e-6)
  } else {
    K <- (K + t(K))/2
  }
  
  X1 <- matrix(1, nrow = length(y), ncol = 1)
  
  fit <- rrBLUP::mixed.solve(y = y, K = K, X = X1, method = "REML")
  
  beta_hat <- as.numeric(fit$beta)               #scalar intercept
  g_hat    <- as.numeric(fit$u)                  #BLUP polygenic effects
  e_hat    <- as.numeric(y - (beta_hat + g_hat)) #conditional residuals
  
  list(
    e = e_hat,
    g_hat = g_hat,
    beta_hat = beta_hat,
    Vu = fit$Vu, Ve = fit$Ve
  )
}

#.compute_T_obs computes the predictive gain statistic T on a fixed train test split
#If fixed_test_id is NULL it creates a new random test set using test_frac and seed
#It fits a Random Forest to training residuals and evaluates MSE improvement on the test set
#T is defined as MSE_null - MSE_full where the null predictor is zero for residuals and the full predictor is the RF
#It returns T the null and full MSE values and the indices defining the split for reuse in permutations

.compute_T_obs <- function(e, X, test_frac = 0.3,
                           rf_trees = 500, mtry = NULL, min_node_size = 1,
                           seed = 123, fixed_test_id = NULL) {
  set.seed(seed)
  n <- length(e)
  
  if (is.null(fixed_test_id)) {
    idx <- sample.int(n)
    n_test <- max(1, round(test_frac * n))
    test_id <- idx[seq_len(n_test)]
  } else {
    test_id <- fixed_test_id
  }
  train_id <- setdiff(seq_len(n), test_id)
  
  #Minimal sanitization for ranger input
  X <- as.matrix(X)
  storage.mode(X) <- "double"
  X[!is.finite(X)] <- 0
  
  X_tr <- X[train_id, , drop = FALSE]
  X_te <- X[test_id,  , drop = FALSE]
  e_tr <- e[train_id]
  e_te <- e[test_id]
  
  p <- ncol(X_tr)
  
  #Guard clause to avoid ranger errors when upstream filtering removes all covariates
  if (is.null(p) || p < 1) {
    stop(sprintf(
      "No covariates found (p=0). X has 0 columns in the training set\ntrain n=%d, test n=%d\nUpstream filtering or sanitize_X likely removed all SNPs. Check ncol(X) before calling residual_perm_test()",
      length(train_id), length(test_id)
    ))
  }
  
  if (is.null(mtry)) mtry <- max(1L, floor(sqrt(p)))
  
  #Null model predicts 0 for test residuals
  mse_null <- mean(e_te^2)
  
  rf <- ranger::ranger(
    dependent.variable.name = "e",
    data = data.frame(e = e_tr, X_tr),
    num.trees = rf_trees,
    mtry = mtry,
    min.node.size = min_node_size,
    importance = "none",
    respect.unordered.factors = TRUE
  )
  
  pred <- predict(rf, data = data.frame(X_te))$predictions
  mse_full <- mean((e_te - pred)^2)
  
  list(
    T = mse_null - mse_full,
    mse_null = mse_null,
    mse_full = mse_full,
    test_id = test_id,
    train_id = train_id
  )
}

#plot_perm_ecdf plots the empirical CDF of permutation T values and marks the observed statistic
#The right tail beyond T_obs corresponds to the empirical p-value region P(T >= T_obs)

plot_perm_ecdf <- function(T_perm, T_obs) {
  df <- data.frame(T_perm = sort(T_perm), F = seq_along(T_perm) / length(T_perm))
  ggplot(df, aes(x = T_perm, y = F)) +
    geom_line(linewidth = 1) +
    geom_vline(xintercept = T_obs) +
    annotate("text", x = T_obs, y = 0, vjust = 1.2,
             label = sprintf("T_obs = %.4f", T_obs)) +
    labs(
      title = "ECDF of T (permutations)",
      subtitle = "Area to the right = P(T >= T_obs)",
      x = "T",
      y = "Fhat_T(t)"
    ) +
    theme_minimal(base_size = 12) +
    geom_area(
      data = subset(df, T_perm >= T_obs),
      aes(x = T_perm, y = F),
      inherit.aes = FALSE,
      alpha = 0.35
    )
}

#plot_perm_hist plots a histogram and kernel density estimate for the permutation null distribution and marks T_obs

plot_perm_hist <- function(T_perm, T_obs) {
  df <- data.frame(T_perm = T_perm)
  ggplot(df, aes(x = T_perm)) +
    geom_histogram(aes(y = after_stat(density)), bins = 30) +
    geom_density() +
    geom_vline(xintercept = T_obs, linewidth = 1) +
    annotate("text", x = T_obs, y = 0, vjust = -0.8,
             label = sprintf("T_obs = %.4f", T_obs)) +
    labs(
      title = "Permutation Null Distribution of T",
      x = "T",
      y = "Density"
    ) +
    theme_minimal(base_size = 12)
}

#residual_perm_test runs the full permutation test using a fixed observed train test split
#It residualizes y once using the kinship matrix then computes T_obs on the observed residuals
#For each permutation it permutes the full residual vector refits the RF on the training set and evaluates on the same test set
#The empirical p-value is computed as (1 + count(T_perm >= T_obs)) / (B + 1)
#Optionally it saves ECDF and histogram plots to disk using out_prefix

residual_perm_test <- function(y, X, K,
                               B = 500, test_frac = 0.3,
                               rf_trees = 500, mtry = NULL, min_node_size = 1,
                               seed = 123, loco_mask = NULL,
                               out_prefix = sprintf("perm_%s", format(Sys.time(), "%Y%m%d_%H%M%S")),
                               save_plots = TRUE) {
  stopifnot(length(y) == nrow(X), length(y) == nrow(K))
  
  #Stage 1 once
  stage1 <- residualize_with_K(y, K, loco_mask, make_psd = TRUE)
  e <- stage1$e
  
  #Observed statistic defines the split used for all permutations
  obs <- .compute_T_obs(e, X, test_frac, rf_trees, mtry, min_node_size, seed)
  test_id <- obs$test_id
  
  #Permutations permute the full residual vector refit RF and evaluate on the fixed split
  set.seed(seed + 1)
  T_perm <- numeric(B)
  
  for (b in seq_len(B)) {
    e_perm <- sample(e, replace = FALSE)
    
    T_perm[b] <- .compute_T_obs(
      e_perm, X,
      test_frac = test_frac,
      rf_trees = rf_trees,
      mtry = mtry,
      min_node_size = min_node_size,
      seed = seed + b,
      fixed_test_id = test_id
    )$T
  }
  
  p_emp <- (1 + sum(T_perm >= obs$T)) / (B + 1)
  
  message(sprintf(
    "Observed gain T_obs = %.3e; p_emp = %.3e\nMSE_null=%.3e, MSE_full=%.3e",
    obs$T, p_emp, obs$mse_null, obs$mse_full
  ))
  
  if (isTRUE(save_plots)) {
    png(sprintf("%s_ecdf.png", out_prefix), width = 1200, height = 900, res = 140)
    print(plot_perm_ecdf(T_perm, obs$T)); dev.off()
    
    png(sprintf("%s_hist.png", out_prefix), width = 1200, height = 900, res = 140)
    print(plot_perm_hist(T_perm, obs$T)); dev.off()
  }
  
  invisible(list(
    T_obs = obs$T,
    p_emp = p_emp,
    mse_null = obs$mse_null,
    mse_full = obs$mse_full,
    T_perm = T_perm,
    test_id = obs$test_id,
    train_id = obs$train_id,
    out_prefix = out_prefix,
    beta_hat = stage1$beta_hat,
    g_hat = stage1$g_hat
  ))
}
