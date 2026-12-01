#---03_mixed_model.R---

#gls_beta_and_resid fits a Gaussian linear mixed model via GLS for fixed effects and BLUP-style prediction for random genetic effects
#Inputs are phenotype y a fixed-effect design matrix Xf a kinship matrix K and variance components sigma_g and sigma_e
#It constructs V = sigma_g^2 K + sigma_e^2 I and uses a guarded Cholesky factor to compute V^{-1} products efficiently
#It estimates beta_hat = (Xf' V^{-1} Xf)^{-1} Xf' V^{-1} y and then computes a genetic effect estimate g_hat = sigma_g^2 K V^{-1} (y - Xf beta_hat)
#It returns the fixed effects genetic effects residuals and cached V and its Cholesky factor for reuse

gls_beta_and_resid <- function(y, Xf, K, sigma_g, sigma_e) {
  stopifnot(length(y) == nrow(K), nrow(K) == ncol(K), nrow(Xf) == length(y))
  y <- as.numeric(y)
  K <- as.matrix(K)
  
  V <- (sigma_g^2) * K + (sigma_e^2) * diag(length(y))
  L <- ensure_pd_chol(V)
  
  Vinv_mult <- function(b) backsolve(L, forwardsolve(t(L), b))
  
  Vinv_y  <- Vinv_mult(y)
  Vinv_Xf <- Vinv_mult(Xf)
  
  XtVinvX <- crossprod(Xf, Vinv_Xf)
  XtVinvY <- crossprod(Xf, Vinv_y)
  beta_hat <- solve(XtVinvX, XtVinvY)
  
  yc <- as.numeric(y - Xf %*% beta_hat)
  Vinv_yc <- Vinv_mult(yc)
  g_hat <- as.numeric((sigma_g^2) * (K %*% Vinv_yc))
  
  resid <- as.numeric(y - Xf %*% beta_hat - g_hat)
  
  list(beta = beta_hat, g_hat = g_hat, resid = resid, V = V, L = L)
}

#ensure_pd_chol computes a Cholesky factor after enforcing symmetry and adding diagonal jitter if needed
#This protects against numerical non-positive-definiteness from rounding or near-singular covariance matrices
#It returns the upper-triangular Cholesky factor L such that t(L) %*% L approximates S with minimal jitter

ensure_pd_chol <- function(S, jitter0=1e-8, max_tries=7) {
  S <- (S + t(S))/2
  for (t in 0:max_tries) {
    eps <- jitter0 * (10^t)
    ok <- TRUE
    L <- tryCatch(chol(S + diag(eps, nrow(S))), error=function(e){ ok<<-FALSE; NULL })
    if (ok) return(L)
  }
  stop("Matrix not PD even with jitter.")
}

#quadform_solve computes the quadratic form x' V^{-1} x using a stable Cholesky-based solve
#It is useful for likelihood calculations and avoids explicitly forming V^{-1}

quadform_solve <- function(V, x) {
  L <- ensure_pd_chol(V)
  z <- forwardsolve(t(L), x)
  sum((backsolve(L, z))^2)
}

#nll_guarded evaluates a guarded negative log-likelihood objective for variance components under an LMM covariance V
#Parameters are par = (sigma_g, sigma_e) constrained to be positive
#If X is NULL it defaults to an intercept-only fixed-effect model
#It returns 0.5*(log|V| + r' V^{-1} r) up to an additive constant which is sufficient for optimization
#It uses penalties for invalid parameters or failed linear algebra to keep optim well-behaved

nll_guarded <- function(par, y, X, K) {
  #par = (sigma_g, sigma_e) > 0
  sg <- par[1]; se <- par[2]
  if (any(!is.finite(par)) || sg <= 0 || se <= 0) return(1e12)
  
  #If X is not provided use an intercept-only design
  if (is.null(X)) X <- matrix(1, nrow = length(y), ncol = 1)
  
  V <- (sg^2) * K + (se^2) * diag(length(y))
  L <- tryCatch(ensure_pd_chol(V), error = function(e) NULL)
  if (is.null(L)) return(1e12)
  
  #GLS via Cholesky
  Vinv_y <- backsolve(L, forwardsolve(t(L), y))
  Vinv_X <- backsolve(L, forwardsolve(t(L), X))
  XtVinvX <- crossprod(X, Vinv_X)
  XtVinvY <- crossprod(X, Vinv_y)
  
  XtVinvX_inv <- tryCatch(solve(XtVinvX), error = function(e) NULL)
  if (is.null(XtVinvX_inv)) return(1e12)
  
  beta_hat <- XtVinvX_inv %*% XtVinvY
  res <- as.numeric(y - X %*% beta_hat)
  
  #Compute r' V^{-1} r using the same Cholesky factor without recomputing it
  z <- backsolve(L, forwardsolve(t(L), res))
  q <- sum(z * z)
  
  logdetV <- 2 * sum(log(diag(L)))
  0.5 * (logdetV + q)  #constant dropped for optimization
}

#optimize_parameters_robust estimates sigma_g and sigma_e by minimizing the guarded objective with multiple starting values
#It intentionally uses an intercept-only fixed-effect model when estimating variance components
#This matches the common stage-1 relatedness adjustment where SNP effects are not included in the variance fit
#It returns the best (sigma_g, sigma_e) pair found by L-BFGS-B under positivity bounds

optimize_parameters_robust <- function(y, X, K) {
  #We ignore SNP covariates here and use intercept-only for variance estimation
  n <- length(y)
  Xf <- matrix(1, nrow = n, ncol = 1)
  
  v <- var(y); if (!is.finite(v)) v <- 1
  starts <- rbind(c(sqrt(v/2), sqrt(v/2)), c(sqrt(0.8*v), sqrt(0.2*v)))
  best <- Inf; pars <- starts[1,]
  
  for (i in 1:nrow(starts)) {
    fit <- tryCatch(
      optim(par = starts[i,], fn = nll_guarded, method = "L-BFGS-B",
            lower = c(1e-6, 1e-6), upper = c(1e3, 1e3),
            y = y, X = Xf, K = K),
      error = function(e) NULL
    )
    if (!is.null(fit) && fit$value < best) { best <- fit$value; pars <- fit$par }
  }
  pars
}
