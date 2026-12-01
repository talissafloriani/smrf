#---06_feature_importance.R---

#get_feature_indices traverses a fitted decision tree and collects the feature indices used in split nodes
#It returns a vector of feature indices and returns NULL for terminal nodes

get_feature_indices <- function(node) {
  if (is.null(node$feature_index)) return(NULL)
  c(node$feature_index,
    get_feature_indices(node$left),
    get_feature_indices(node$right))
}

#calculate_feature_importance computes a simple split-frequency importance across an ensemble of trees
#For each tree it counts how often each feature index appears in any internal split node
#Importance is reported as the average count per tree normalized by the number of trees
#n_features defines the maximum valid feature index used to size and guard the importance vector

calculate_feature_importance <- function(trees, n_features) {
  imp <- numeric(n_features)
  for (tree in trees) {
    idx <- get_feature_indices(tree)
    for (j in idx) if (!is.null(j) && j<=n_features) imp[j] <- imp[j] + 1
  }
  imp / length(trees)
}