#---05_mrf_fit.R---

#fit_mixed_random_forest fits a two-stage Mixed Random Forest model for genotype-phenotype association
#Stage 1 fits an intercept-only linear mixed model using the kinship matrix to adjust for relatedness
#Variance components sigma_g and sigma_e are estimated under the intercept-only covariance structure
#Fixed effects are estimated by GLS and random genetic effects are predicted to obtain conditional residuals
#Stage 2 trains a Random Forest on the stage-1 residuals using the genotype feature matrix
#It returns the fitted trees estimated variance components and the stage-1 BLUE and BLUP components

fit_mixed_random_forest <- function(X, y, K, n_estimators = 100, max_depth = NULL) {
  stopifnot(is.matrix(X), is.numeric(y), nrow(X) == length(y), nrow(K) == length(y))
  
  #1)Estimate variance components (sigma_g, sigma_e) under an intercept-only LMM
  pars <- optimize_parameters_robust(y, NULL, K)
  sigma_g <- pars[1]; sigma_e <- pars[2]
  
  #2)Stage 1 compute GLS fixed-effect estimate and BLUP-style genetic effect then form conditional residuals
  Xf <- matrix(1, nrow = length(y), ncol = 1)
  gls <- gls_beta_and_resid(y, Xf, K, sigma_g, sigma_e)
  e <- gls$resid
  
  #3)Stage 2 sanitize predictors and fit a Random Forest on the residualized response
  Xrf <- sanitize_X(X)
  trees <- fit_random_forest(Xrf, e, n_estimators = n_estimators, max_depth = max_depth)
  
  list(
    trees = trees,
    sigma_g = sigma_g, sigma_e = sigma_e,
    beta_hat = as.numeric(gls$beta),
    g_hat = gls$g_hat
  )
}