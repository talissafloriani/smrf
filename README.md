# SMRF

**SMRF** stands for **Statistical-genomics Mixed Random Forest**.

SMRF is a machine-learning framework for analyzing genome-wide marker data while accounting for genetic relatedness among individuals. The method combines a mixed-model adjustment with a random forest trained on relatedness-adjusted trait values.

This repository contains the code and documentation needed to run the SMRF workflow described in the associated manuscript.

## Website

The tutorial is available here:

https://talissafloriani.github.io/SMRF/

## What SMRF does

SMRF uses a two-stage procedure:

1. **Mixed-model adjustment**  
   An intercept-only linear mixed model is fitted using a kinship matrix to adjust the phenotype for genetic relatedness and polygenic background effects.

2. **Random forest modeling**  
   A random forest is trained on the adjusted response using genome-wide SNP markers as predictors.

The main marker-level output is **feature importance**, which is used to prioritize genomic regions.

In this workflow, SMRF localization is based on nonzero feature importance:

```r
feature_importance > 0
```

SMRF localization and SMRF statistical significance are interpreted separately. Formal global significance requires an empirical residual permutation test.

## Repository structure

```text
SMRF/
├── README.md
├── index.qmd
├── _quarto.yml
├── styles.scss
├── docs/
├── R/
│   ├── 01_io_utils.R
│   ├── 02_preprocess.R
│   ├── 03_mixed_model.R
│   ├── 04_tree_core.R
│   ├── 05_mrf_fit.R
│   ├── 06_feature_importance.R
│   └── 07_permutation_tests.R
├── scripts/
│   ├── run_smrf_example.R
│   └── legacy_full_smrf_workflow.R
├── manuscript_pipeline/   # cluster scripts that ran the manuscript simulations
├── data/
└── outputs/
```

## R package and pilot app

The SMRF functions are also available as an installable R package, **smrfR**, with a fast tree engine, a small maize (Ames) example and a Shiny app that runs a pilot analysis step by step: [talissafloriani/smrfR](https://github.com/talissafloriani/smrfR).

```r
remotes::install_github("talissafloriani/smrfR")
smrfR::run_smrf_app()
```

## Main scripts

| Script | Purpose |
|---|---|
| `R/01_io_utils.R` | Input/output utilities, sample ID normalization, genotype recoding, and kinship-matrix reading |
| `R/02_preprocess.R` | Genotype matrix cleaning, zero-variance marker removal, marker centering, and MAF calculation |
| `R/03_mixed_model.R` | Mixed-model functions for variance-component estimation and residual adjustment |
| `R/04_tree_core.R` | Regression-tree and random-forest construction |
| `R/05_mrf_fit.R` | Main SMRF fitting wrapper combining the mixed-model and random-forest stages |
| `R/06_feature_importance.R` | Marker-level feature-importance calculation |
| `R/07_permutation_tests.R` | Optional residual permutation test for global SMRF significance |
| `scripts/run_smrf_example.R` | Minimal example showing how to source and run the SMRF modules |

## Minimal usage

From the repository root:

```r
source("R/01_io_utils.R")
source("R/02_preprocess.R")
source("R/03_mixed_model.R")
source("R/04_tree_core.R")
source("R/05_mrf_fit.R")
source("R/06_feature_importance.R")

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
```

## Manuscript simulation pipeline

The scripts that ran the simulation study on the Illinois Campus Cluster (Slurm arrays, per-replicate SMRF and GEMMA runners, input preparation and simulation settings) are in [`manuscript_pipeline/`](manuscript_pipeline/). See its README for the scenario-to-script map.

## Required inputs

SMRF requires:

- `X`: individual-by-marker genotype matrix;
- `y`: numeric phenotype vector;
- `K`: individual-by-individual kinship or relationship matrix.

The genotype matrix should use numeric allele coding:

```text
-1 = homozygote for one allele
 0 = heterozygote
+1 = homozygote for the alternative allele
```

## Data availability

Large cassava and maize datasets are archived separately in Figshare and are not stored in this GitHub repository.


This repository stores code, documentation, and small example files only.

## Citation

Please cite the associated SMRF manuscript and archived dataset when using this workflow.

Floriani, Talissa; Godoy dos Santos, Jenifer Camila; D. Priest, Henry; Viana, João Paulo Gomes; Fliege, Christina; Lipka, Alexander E. (2026). Beyond additive GWAS: statistical-genomics mixed random forest (SMRF) for complex genetic architecture. figshare. Dataset. https://doi.org/10.6084/m9.figshare.33440008.v1
