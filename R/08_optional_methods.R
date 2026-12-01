#---08_optional_methods.R---

# Optional methods for SMRF.
# This file only adds new functions; it does not change any function in R/01-07,
# so sourcing R/01-07 alone still reproduces the published analysis.
# Source it after R/01-07.
#
#   fit_mixed_random_forest_opt()  SMRF with a choice of split criterion, mtry and kernel
#   fit_random_forest_opt(), build_tree_opt(), split_criterion_opt()
#   fit_random_forest_fast()       same trees as the published code, several times faster
#   gaussian_kernel()              Gaussian relationship matrix for Stage 1
#   mdi_importance()               mean decrease in impurity
#   permutation_importance()       out-of-bag permutation importance (optionally conditional)
#   cosplit_pairs()                parent-child SNP pairs on tree paths (interaction footprint)
#   add_polygenic_background()     kinship-based polygenic term for simulated traits
#
# With criterion = "unweighted" and mtry = NULL, fit_random_forest_opt() grows the same
# trees as fit_random_forest() for the same seed (checked in tests/check_optional_methods.R).

# ------------------------------------------------------------------ trees

node_sse <- function(v) sum((v - mean(v))^2)

#criterion = "unweighted"  MSE_L + MSE_R             (as published)
#criterion = "weighted"    (N_L*MSE_L + N_R*MSE_R)/N  (standard CART)
#features = NULL tries every SNP; otherwise only the listed columns
split_criterion_opt <- function(X, y, tol = 1e-12, random_tie_break = TRUE,
                            criterion = c("unweighted", "weighted"), features = NULL) {
  criterion <- match.arg(criterion)
  if (is.null(features)) features <- seq_len(ncol(X))
  cand_j <- integer(0); cand_t <- numeric(0); cand_v <- numeric(0)
  best <- Inf

  for (j in features) {
    xj <- X[, j]
    ok <- !is.na(xj) & !is.na(y)
    xj_ok <- xj[ok]
    y_ok <- y[ok]
    if (length(xj_ok) <= 1) next

    thresholds <- sort(unique(xj_ok))
    if (length(thresholds) < 2) next
    thresholds <- thresholds[-length(thresholds)]  # all observed values except the maximum

    n_ok <- length(y_ok)
    for (t in thresholds) {
      left <- xj_ok <= t
      nl <- sum(left); nr <- n_ok - nl
      if (nl == 0 || nr == 0) next
      sse_l <- node_sse(y_ok[left]); sse_r <- node_sse(y_ok[!left])
      val <- if (criterion == "unweighted") sse_l / nl + sse_r / nr else (sse_l + sse_r) / n_ok
      cand_j <- c(cand_j, j); cand_t <- c(cand_t, t); cand_v <- c(cand_v, val)
      if (val < best) best <- val
    }
  }

  if (!length(cand_v)) return(NULL)
  ids <- which(cand_v <= best + tol)
  pick <- if (random_tie_break) ids[sample.int(length(ids), 1)] else ids[1]

  list(
    feature_index = cand_j[pick],
    threshold = cand_t[pick],
    mse = cand_v[pick],
    feature_indices_min = unique(cand_j[ids])
  )
}

#build_tree_opt recursively grows a regression tree.
#It stops at a single observation, at max_depth, or when no valid split exists.
build_tree_opt <- function(X, y, max_depth = NULL, depth = 0, tol = 1e-12, random_tie_break = TRUE,
                       criterion = "unweighted", mtry = NULL) {
  y_obs <- y[!is.na(y)]
  leaf <- function() list(prediction = mean(y, na.rm = TRUE), n = length(y_obs))

  if (nrow(X) <= 1 || length(y_obs) <= 1 || (!is.null(max_depth) && depth >= max_depth)) {
    return(leaf())
  }

  features <- if (is.null(mtry) || mtry >= ncol(X)) NULL else sort(sample.int(ncol(X), mtry))
  split <- split_criterion_opt(X, y, tol = tol, random_tie_break = random_tie_break,
                           criterion = criterion, features = features)
  if (is.null(split)) return(leaf())

  xj <- X[, split$feature_index]
  left_mask <- !is.na(xj) & (xj <= split$threshold)
  right_mask <- !is.na(xj) & (xj > split$threshold)
  if (sum(left_mask) == 0 || sum(right_mask) == 0) return(leaf())

  ok <- !is.na(y)
  impurity_decrease <- node_sse(y[ok]) - node_sse(y[left_mask & ok]) - node_sse(y[right_mask & ok])

  list(
    feature_index = split$feature_index,
    threshold = split$threshold,
    feature_indices_min = split$feature_indices_min,
    n = length(y_obs),
    impurity_decrease = impurity_decrease,
    left = build_tree_opt(X[left_mask, , drop = FALSE], y[left_mask],
                      max_depth = max_depth, depth = depth + 1, tol = tol,
                      random_tie_break = random_tie_break, criterion = criterion, mtry = mtry),
    right = build_tree_opt(X[right_mask, , drop = FALSE], y[right_mask],
                       max_depth = max_depth, depth = depth + 1, tol = tol,
                       random_tie_break = random_tie_break, criterion = criterion, mtry = mtry)
  )
}

#fit_random_forest_opt grows n_estimators trees, each on a bootstrap sample.
#The bootstrap indices are stored on each tree so out-of-bag rows can be used for permutation importance.
fit_random_forest_opt <- function(X, y, n_estimators = 100, max_depth = NULL,
                              tol = 1e-12, random_tie_break = TRUE,
                              criterion = "unweighted", mtry = NULL) {
  lapply(seq_len(n_estimators), function(i) {
    idx <- sample(seq_len(nrow(X)), replace = TRUE)
    tree <- build_tree_opt(X[idx, , drop = FALSE], y[idx],
                       max_depth = max_depth, tol = tol, random_tie_break = random_tie_break,
                       criterion = criterion, mtry = mtry)
    attr(tree, "inbag") <- idx
    tree
  })
}


# ------------------------------------------------------------------ fast tree engine
# Grows exactly the same trees as fit_random_forest() / fit_random_forest_opt() for the same seed
# (checked in tests/check_optional_methods.R), but searches all SNPs of a node at once with matrix
# products instead of looping over SNPs and thresholds. Each marker column is coded once by its
# distinct values (at most 3 for SNP genotypes), and a node's left-child counts, sums and sums of
# squares for every SNP come from crossprod(G == k, cbind(1, y, y^2)).
# About 7 to 16 times faster in benchmarks (956 individuals, 300 to 20,000 SNPs).
# Requires complete data, which sanitize_X() guarantees.

# Precompute once per forest: integer level codes per column (1 = lowest value) and the level values.
encode_levels <- function(X) {
  lev <- lapply(seq_len(ncol(X)), function(j) sort(unique(X[, j])))
  G <- matrix(0L, nrow(X), ncol(X))
  for (j in seq_len(ncol(X))) G[, j] <- match(X[, j], lev[[j]])
  K <- max(lengths(lev))
  Lv <- matrix(NA_real_, K, ncol(X)); for (j in seq_len(ncol(X))) Lv[seq_along(lev[[j]]), j] <- lev[[j]]
  list(G = G, Lv = Lv, K = K)
}
# Node-level split search on level codes G (rows of the node). Same candidates and order as split_criterion_opt.
split_criterion_codes <- function(G, Lv, y, tol = 1e-12, random_tie_break = TRUE,
                                  criterion = "unweighted", features = NULL) {
  if (!is.null(features)) { G <- G[, features, drop = FALSE]; Lv <- Lv[, features, drop = FALSE] } else features <- seq_len(ncol(G))
  n <- length(y); K <- nrow(Lv); p <- ncol(G)
  if (n <= 1 || K < 2) return(NULL)
  y2 <- y^2; Sy <- sum(y); Sy2 <- sum(y2)
  # left-node counts, sums and sums of squares for each threshold level k < K, built cumulatively
  Y3 <- cbind(1, y, y2)
  cN <- matrix(0, K, p); cS <- matrix(0, K, p); cQ <- matrix(0, K, p)
  acc <- matrix(0, p, 3)
  for (k in seq_len(K - 1)) {
    acc <- acc + crossprod(G == k, Y3)
    cN[k, ] <- acc[, 1]; cS[k, ] <- acc[, 2]; cQ[k, ] <- acc[, 3]
  }
  present <- rbind(cN[1, , drop = FALSE] > 0, if (K > 2) (cN[2:(K - 1), , drop = FALSE] - cN[1:(K - 2), , drop = FALSE]) > 0)
  # a threshold at level k is valid if level k occurs in the node and some higher level does too
  top_ok <- n - cN[seq_len(K - 1), , drop = FALSE] > 0
  V <- matrix(NA_real_, K - 1, p)
  for (k in seq_len(K - 1)) {
    nl <- cN[k, ]; nr <- n - nl
    sl <- cQ[k, ] - cS[k, ]^2 / nl; sr <- (Sy2 - cQ[k, ]) - (Sy - cS[k, ])^2 / nr
    v <- if (criterion == "unweighted") sl / nl + sr / nr else (sl + sr) / n
    v[!present[k, ] | !top_ok[k, ] | nl == 0 | nr == 0] <- NA
    V[k, ] <- v
  }
  if (all(is.na(V))) return(NULL)
  best <- min(V, na.rm = TRUE)
  idx <- which(!is.na(V) & V <= best + tol)
  pick <- if (random_tie_break) idx[sample.int(length(idx), 1)] else idx[1]
  col <- function(i) (i - 1) %/% (K - 1) + 1; row <- function(i) (i - 1) %% (K - 1) + 1
  list(feature_index = features[col(pick)], threshold = Lv[row(pick), col(pick)], mse = V[pick],
       feature_indices_min = unique(features[col(idx)]))
}
build_tree_codes <- function(G, Lv, y, max_depth = NULL, depth = 0, tol = 1e-12, random_tie_break = TRUE,
                             criterion = "unweighted", mtry = NULL) {
  leaf <- function() list(prediction = mean(y), n = length(y))
  if (length(y) <= 1 || (!is.null(max_depth) && depth >= max_depth)) return(leaf())
  features <- if (is.null(mtry) || mtry >= ncol(G)) NULL else sort(sample.int(ncol(G), mtry))
  s <- split_criterion_codes(G, Lv, y, tol, random_tie_break, criterion, features)
  if (is.null(s)) return(leaf())
  lev_idx <- match(s$threshold, Lv[, s$feature_index])
  left <- G[, s$feature_index] <= lev_idx
  if (!any(left) || all(left)) return(leaf())
  list(feature_index = s$feature_index, threshold = s$threshold, feature_indices_min = s$feature_indices_min,
       n = length(y), impurity_decrease = sum((y-mean(y))^2) - sum((y[left]-mean(y[left]))^2) - sum((y[!left]-mean(y[!left]))^2),
       left = build_tree_codes(G[left, , drop = FALSE], Lv, y[left], max_depth, depth + 1, tol, random_tie_break, criterion, mtry),
       right = build_tree_codes(G[!left, , drop = FALSE], Lv, y[!left], max_depth, depth + 1, tol, random_tie_break, criterion, mtry))
}
fit_random_forest_fast <- function(X, y, n_estimators = 100, max_depth = NULL, tol = 1e-12,
                                   random_tie_break = TRUE, criterion = "unweighted", mtry = NULL) {
  if (anyNA(X) || anyNA(y)) stop("fit_random_forest_fast needs complete data (use sanitize_X)")
  E <- encode_levels(X)
  lapply(seq_len(n_estimators), function(i) {
    idx <- sample(seq_len(nrow(X)), replace = TRUE)
    tr <- build_tree_codes(E$G[idx, , drop = FALSE], E$Lv, y[idx], max_depth, 0, tol, random_tie_break, criterion, mtry)
    attr(tr, "inbag") <- idx; tr
  })
}

# ------------------------------------------------------------------ SMRF fit

#fit_mixed_random_forest_opt is fit_mixed_random_forest() with the options above.
#K can be any relationship matrix, e.g. VanRaden or gaussian_kernel(X).
#It also returns `markers` (the SNPs kept after sanitize_X() drops constant columns, so
#importance values can be labelled correctly) and `residuals` (the Stage 1 adjusted trait).
fit_mixed_random_forest_opt <- function(X, y, K, n_estimators = 100, max_depth = NULL,
                                        criterion = "unweighted", mtry = NULL,
                                        engine = c("original", "fast")) {
  engine <- match.arg(engine)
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
  keep <- apply(as.matrix(X), 2, function(v) { v[!is.finite(v)] <- 0; sd(v, na.rm = TRUE) != 0 })
  markers <- if (!is.null(colnames(Xrf))) colnames(Xrf) else which(keep)
  grow <- if (engine == "fast") fit_random_forest_fast else fit_random_forest_opt
  trees <- grow(Xrf, e, n_estimators = n_estimators, max_depth = max_depth,
                                 criterion = criterion, mtry = mtry)
  
  list(
    trees = trees,
    markers = markers,
    residuals = e,
    sigma_g = sigma_g, sigma_e = sigma_e,
    beta_hat = as.numeric(gls$beta),
    g_hat = gls$g_hat
  )
}
#gaussian_kernel builds a Gaussian (RBF) relationship matrix from the marker matrix
#K_ik = exp(-d_ik^2 / (theta * median(d^2))), where d_ik is the Euclidean distance between
#individuals i and k over all markers. Unlike the additive VanRaden matrix, this kernel also
#captures non-additive (dominance and epistatic) similarity between individuals.
#It is offered as a Stage 1 alternative, double check with Camila's code
gaussian_kernel <- function(X, theta = 1) {
  X <- as.matrix(X)
  X[!is.finite(X)] <- 0
  sq <- rowSums(X^2)
  D2 <- outer(sq, sq, "+") - 2 * tcrossprod(X)
  D2[D2 < 0] <- 0
  scale_d <- stats::median(D2[upper.tri(D2)])
  K <- exp(-D2 / (theta * scale_d))
  dimnames(K) <- list(rownames(X), rownames(X))
  K
}

#mdi_importance: mean decrease in impurity. Each internal node credits its chosen SNP with the
#reduction in residual sum of squares it produced; totals are averaged over trees.
mdi_importance <- function(trees, n_features) {
  acc <- function(node, imp) {
    if (is.null(node$feature_index)) return(imp)
    if (!is.null(node$impurity_decrease)) {
      imp[node$feature_index] <- imp[node$feature_index] + node$impurity_decrease
    }
    acc(node$right, acc(node$left, imp))
  }
  imp <- numeric(n_features)
  for (tr in trees) imp <- acc(tr, imp)
  imp / length(trees)
}

#split_features lists the SNP indices a tree splits on (so permutation only touches those)
split_features <- function(node) {
  if (is.null(node$feature_index)) return(integer(0))
  c(node$feature_index, split_features(node$left), split_features(node$right))
}

#permutation_importance: out-of-bag increase in MSE when one SNP is shuffled.
#For each tree, OOB rows are those not in its bootstrap sample (attr "inbag").
#Only SNPs that a tree actually splits on can change its predictions, so other SNPs score 0.
#conditional = TRUE shuffles SNP j only within strata of its most correlated SNPs
#(Strobl et al. 2008 idea), which reduces the credit LD partners get from each other.
#Correlated SNPs are searched only among the window_cols columns on each side of SNP j
#(columns are assumed to be in genomic order), which keeps this feasible genome-wide.
permutation_importance <- function(trees, X, y, conditional = FALSE, n_cond = 3, min_r2 = 0.2,
                                   window_cols = 200) {
  X <- as.matrix(X); p <- ncol(X); n <- nrow(X)
  imp <- numeric(p); cnt <- numeric(p)
  strata_for <- function(j, rows) {
    if (!conditional) return(rep(1L, length(rows)))
    idx <- setdiff(max(1, j - window_cols):min(p, j + window_cols), j)
    r2 <- as.numeric(suppressWarnings(stats::cor(X[rows, j], X[rows, idx, drop = FALSE]))^2)
    r2[!is.finite(r2)] <- 0
    top <- order(-r2)[seq_len(min(n_cond, length(idx)))]
    others <- idx[top[r2[top] >= min_r2]]
    if (!length(others)) return(rep(1L, length(rows)))
    as.integer(interaction(as.data.frame(round(X[rows, others, drop = FALSE], 6)), drop = TRUE))
  }
  for (tr in trees) {
    inbag <- attr(tr, "inbag")
    if (is.null(inbag)) stop("Trees lack bootstrap indices; refit with fit_random_forest_opt().")
    oob <- setdiff(seq_len(n), unique(inbag))
    if (length(oob) < 2) next
    Xo <- X[oob, , drop = FALSE]
    base <- mean((y[oob] - apply(Xo, 1, function(x) predict_tree(tr, x)))^2)
    for (j in unique(split_features(tr))) {
      Xp <- Xo
      st <- strata_for(j, oob)
      for (s in unique(st)) {
        w <- which(st == s)
        if (length(w) > 1) Xp[w, j] <- Xp[sample(w), j]
      }
      perm <- mean((y[oob] - apply(Xp, 1, function(x) predict_tree(tr, x)))^2)
      imp[j] <- imp[j] + (perm - base)
    }
    cnt <- cnt + 1
  }
  imp / max(cnt)
}

#cosplit_pairs: for every parent-child pair of internal nodes on a tree path, records the
#two SNPs used. Returns counts per unordered SNP pair, averaged over trees. A high count
#means the forest repeatedly conditions one SNP's split on the other, which is the
#tree-level footprint of an interaction (but not proof of epistasis by itself).
cosplit_pairs <- function(trees, markers = NULL) {
  pairs <- list()
  walk <- function(node) {
    if (is.null(node$feature_index)) return(invisible())
    for (child in list(node$left, node$right)) {
      if (!is.null(child$feature_index) && child$feature_index != node$feature_index) {
        a <- min(node$feature_index, child$feature_index); b <- max(node$feature_index, child$feature_index)
        pairs[[length(pairs) + 1]] <<- c(a, b)
      }
      walk(child)
    }
  }
  for (tr in trees) walk(tr)
  if (!length(pairs)) return(data.frame(snp_a = character(0), snp_b = character(0), cosplit = numeric(0)))
  m <- do.call(rbind, pairs)
  key <- paste(m[, 1], m[, 2])
  tab <- table(key)
  ab <- do.call(rbind, strsplit(names(tab), " "))
  out <- data.frame(a = as.integer(ab[, 1]), b = as.integer(ab[, 2]),
                    cosplit = as.numeric(tab) / length(trees))
  lab <- function(i) if (is.null(markers)) as.character(i) else as.character(markers[i])
  out <- data.frame(snp_a = lab(out$a), snp_b = lab(out$b), cosplit = out$cosplit)
  out[order(-out$cosplit), ]
}

#add_polygenic_background adds a heritable polygenic term to simulated traits
#here the null scenario could also have a polygenic background
#g ~ N(0, sigma_g^2 K), scaled so that g explains h2_poly of the final phenotypic variance.
#y0 is the existing trait (e.g. a simplePHENOTYPES null trait, which is pure noise).
add_polygenic_background <- function(y0, K, h2_poly, seed = NULL) {
  stopifnot(length(y0) == nrow(K), h2_poly >= 0, h2_poly < 1)
  if (!is.null(seed)) set.seed(seed)
  K <- (as.matrix(K) + t(as.matrix(K))) / 2
  ev <- eigen(K, symmetric = TRUE)
  ev$values[ev$values < 0] <- 0
  g <- as.numeric(ev$vectors %*% (sqrt(ev$values) * stats::rnorm(length(y0))))
  g <- (g - mean(g)) / stats::sd(g)
  e <- (y0 - mean(y0)) / stats::sd(y0)
  sqrt(h2_poly) * g + sqrt(1 - h2_poly) * e
}
