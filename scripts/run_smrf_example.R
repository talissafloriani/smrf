suppressPackageStartupMessages({
  library(data.table)
})

source("R/01_io_utils.R")
source("R/02_preprocess.R")
source("R/03_mixed_model.R")
source("R/04_tree_core.R")
source("R/05_mrf_fit.R")
source("R/06_feature_importance.R")

dir.create("outputs", showWarnings = FALSE, recursive = TRUE)

input_file <- "data/example_smrf_inputs.rds"

if (!file.exists(input_file)) {
  stop(
    "Missing data/example_smrf_inputs.rds\n",
    "Create an RDS object containing: X, y, K, and marker_names.\n",
    "X should be an individual-by-marker genotype matrix.\n",
    "y should be a numeric phenotype vector.\n",
    "K should be an individual-by-individual kinship matrix."
  )
}

obj <- readRDS(input_file)

X <- obj$X
y <- obj$y
K <- obj$K

if (!is.null(obj$marker_names)) {
  colnames(X) <- obj$marker_names
}

set.seed(1)

fit <- fit_mixed_random_forest(
  X = as.matrix(X),
  y = as.numeric(y),
  K = as.matrix(K),
  n_estimators = 100,
  max_depth = 10
)

fi <- calculate_feature_importance(
  trees = fit$trees,
  n_features = ncol(X)
)

feature_importance <- data.table(
  marker = colnames(X),
  feature_importance = as.numeric(fi)
)

feature_importance <- feature_importance[order(-feature_importance)]

fwrite(
  feature_importance,
  "outputs/example_feature_importance.csv"
)

cat("Saved outputs/example_feature_importance.csv\n")
print(head(feature_importance, 10))
