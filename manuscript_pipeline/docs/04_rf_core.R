#---04_rf_core.R---

#split_criterion searches for the best binary split across all features and unique observed thresholds
#For each candidate split it partitions the data and computes the sum of within-node mean squared errors
#The split minimizing the total MSE is selected
#It returns a list with the selected feature index and threshold or NULL if no valid split is found

split_criterion <- function(X, y) {
  best <- NULL; best_mse <- Inf
  for (j in 1:ncol(X)) {
    thresholds <- unique(X[,j])
    for (t in thresholds) {
      left <- X[,j] <= t
      if (sum(left)==0 || sum(!left)==0) next
      mse <- mean((y[left]-mean(y[left]))^2) + mean((y[!left]-mean(y[!left]))^2)
      if (mse < best_mse) { best_mse <- mse; best <- list(feature_index=j, threshold=t) }
    }
  }
  best
}

#build_tree recursively constructs a regression tree using greedy variance reduction
#Stopping criteria are a single observation or reaching max_depth if specified
#At terminal nodes the prediction is the mean response within the node
#Internal nodes store the splitting feature threshold and child subtrees

build_tree <- function(X, y, max_depth=NULL, depth=0) {
  if (nrow(X)<=1 || (!is.null(max_depth) && depth>=max_depth))
    return(list(prediction=mean(y)))
  split <- split_criterion(X, y)
  if (is.null(split)) return(list(prediction=mean(y)))
  left_mask <- X[,split$feature_index] <= split$threshold
  list(
    feature_index=split$feature_index,
    threshold=split$threshold,
    left=build_tree(X[left_mask,,drop=FALSE], y[left_mask], max_depth, depth+1),
    right=build_tree(X[!left_mask,,drop=FALSE], y[!left_mask], max_depth, depth+1)
  )
}

#fit_random_forest builds an ensemble of bootstrap-aggregated regression trees
#Each tree is trained on a bootstrap sample of the original data
#The function returns a list of fitted tree objects

fit_random_forest <- function(X, y, n_estimators=100, max_depth=NULL) {
  lapply(1:n_estimators, function(i){
    idx <- sample(1:nrow(X), replace=TRUE)
    build_tree(X[idx,,drop=FALSE], y[idx], max_depth)
  })
}

#predict_tree generates a prediction for a single observation by traversing the tree recursively
#If the node is terminal it returns the stored mean prediction
#Otherwise it routes the observation left or right based on the split rule

predict_tree <- function(tree, x){
  if (!is.null(tree$prediction)) return(tree$prediction)
  if (x[tree$feature_index] <= tree$threshold)
    predict_tree(tree$left, x)
  else predict_tree(tree$right, x)
}

#predict_forest generates predictions for all observations by averaging predictions across trees
#This implements bagging which reduces variance relative to a single tree

predict_forest <- function(trees, X){
  apply(X, 1, function(x) mean(sapply(trees, predict_tree, x)))
}