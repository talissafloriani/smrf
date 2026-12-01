#---02_preprocess.R---

#sanitize_X standardizes a genotype/feature matrix for downstream modeling
#It converts the input to a numeric matrix and replaces non-finite values with 0
#It removes zero-variance columns to avoid singularities and useless predictors
#It mean-centers each column without scaling the variance to keep the original units
#It replaces any non-finite values created during centering with 0

sanitize_X <- function(X) {
  X <- as.matrix(X)
  X[!is.finite(X)] <- 0
  zv <- apply(X, 2, function(v) sd(v, na.rm=TRUE) == 0)
  if (any(zv)) X <- X[, !zv, drop=FALSE]
  X <- scale(X, center=TRUE, scale=FALSE)
  X[!is.finite(X)] <- 0
  X
}

#compute_maf computes minor allele frequency for each marker in an encoded genotype matrix
#Genotypes must be coded as 1 for AA 0 for AB and -1 for BB
#It counts called genotypes per marker and estimates the allele-1 frequency p1
#MAF is returned as min(p1, 1-p1) and markers with zero called genotypes return NA

compute_maf <- function(X) {
  nAA <- colSums(X== 1L, na.rm=TRUE)
  nAB <- colSums(X== 0L, na.rm=TRUE)
  nBB <- colSums(X==-1L, na.rm=TRUE)
  n_called <- nAA + nAB + nBB
  p1 <- (2*nAA + nAB)/(2*pmax(n_called,1L))
  maf <- pmin(p1, 1-p1)
  maf[n_called==0] <- NA_real_
  maf
}