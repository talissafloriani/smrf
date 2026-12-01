#get_feature_indices traverses a fitted decision tree and collects the feature indices tied at the minimum split criterion
#For each internal node it returns the set of SNPs that minimize the node-level MSE split
#It returns an empty vector for terminal nodes

get_feature_indices <- function(node) {
  if (is.null(node$feature_index)) return(integer(0))
  
  current <- if (!is.null(node$feature_indices_min)) node$feature_indices_min else node$feature_index
  
  c(
    current,
    get_feature_indices(node$left),
    get_feature_indices(node$right)
  )
}

#accumulate_feature_importance traverses the tree and assigns fractional credit
#If k SNPs are tied at the minimum MSE split in a node, each receives 1/k credit
#This keeps the contribution of each node equal to one while recognizing tied minimizing SNPs

accumulate_feature_importance <- function(node, imp) {
  if (is.null(node$feature_index)) return(imp)
  
  idx <- if (!is.null(node$feature_indices_min)) node$feature_indices_min else node$feature_index
  idx <- unique(idx[!is.na(idx) & idx >= 1 & idx <= length(imp)])
  
  if (length(idx) > 0) {
    w <- 1 / length(idx)
    imp[idx] <- imp[idx] + w
  }
  
  imp <- accumulate_feature_importance(node$left, imp)
  imp <- accumulate_feature_importance(node$right, imp)
  imp
}

#calculate_feature_importance computes split-frequency importance across an ensemble of trees
#For each internal node, all SNPs tied at the minimum split criterion are counted
#Fractional credit is used so that each node contributes a total weight of one
#Importance is reported as the average contribution per tree

calculate_feature_importance <- function(trees, n_features) {
  imp <- numeric(n_features)
  
  for (tree in trees) {
    imp <- accumulate_feature_importance(tree, imp)
  }
  
  imp / length(trees)
}