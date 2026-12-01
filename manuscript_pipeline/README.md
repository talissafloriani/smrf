# Manuscript pipeline (Illinois Campus Cluster)

This folder holds the scripts that actually ran the SMRF simulation study in the manuscript
*Beyond additive GWAS: statistical-genomics mixed random forest (SMRF) for complex genetic architecture*.
They were copied from the cluster project folder (`~/smrf_project`) with its layout unchanged,
so every runner still finds its inputs relative to that project root.

These are the scripts as they were run. They are kept for transparency and reproducibility, not as a
polished interface. For running SMRF on new data, use the functions in `../R/` and the tutorial.

Large inputs and outputs (HapMap genotypes, kinship matrices, simulated phenotypes, per-replicate
results, GEMMA outputs, logs) are not stored here. See the Figshare data release cited in the main README.

## Layout

| Folder / file | Contents |
|---|---|
| `docs/01_*.R` to `docs/07_*.R` | SMRF core functions sourced by every runner. `01`, `02`, `03`, `05` and `07` are identical to `../R/`. `04_tree_core_new.R` and `06_feature_importance_new.R` are identical to `../R/04_tree_core.R` and `../R/06_feature_importance.R`. `04_rf_core.R` is an earlier tree implementation that the runners do not use. |
| `docs/00_*.R`, `docs/01_*`–`02_*` (non-core), `docs/04_*`, `docs/10_*`–`19_*` | Input preparation: genotype conversion, kinship, LD-window inputs, GEMMA phenotype files, PLINK extract lists, QTN LD-tagging summaries |
| `docs/08_run_smrf_*.R` | Per-replicate SMRF runners (Stage 1 + Stage 2 + feature importance, and the permutation test where enabled) |
| `docs/09_run_perm_only_*.R` | Permutation test run separately on replicates whose SMRF fit already existed |
| `docs/*_run_gemma_*.sh` | Per-replicate GEMMA runs (the unified LMM benchmark) |
| `docs/20_*`–`27_*` | Plotting scripts for the LD-window and null figures |
| `slurm/` | Slurm array job scripts, one array task per replicate |
| `simulation_settings/` | `simplePHENOTYPES` scripts, plus `Log_Sim.txt` and the selected QTN lists for each simulated scenario |
| `fix_*_pheno_ids.R` | One-off scripts that aligned phenotype sample IDs with the genotype IDs |

## How a run is launched

Each Slurm script runs one runner per array task, with the task ID as the replicate number, for example:

```bash
sbatch slurm/run_smrf_weak_additive_ic_array.sh    # array 1-100
# runs: Rscript docs/08_run_smrf_replicate_weak_additive.R ${SLURM_ARRAY_TASK_ID} ~/smrf_project
```

Results are written to `results/<scenario>/rep_XXX/`. Seeds depend on the replicate (`seed = 1000 + rep`,
`perm_seed = 5000 + rep`).

## Scenario to script map

| Scenario | Slurm script | Runner |
|---|---|---|
| Maize null | `run_smrf_null_scavenger_fast.sh` | `08_run_smrf_replicate_null.R` |
| Maize weak additive | `run_smrf_weak_additive_ic_array.sh` | `08_run_smrf_replicate_weak_additive.R` |
| Maize strong additive, LD windows | `run_smrf_strong_additive_ld_secondary_array.sh` | `08_run_smrf_replicate_strong_additive_ld_auto.R` |
| Maize weak additive, LD windows | `run_smrf_maize_weak_additive_global_ld_array_secondary.sh` | `08_run_smrf_replicate_weak_additive_global_ld_auto.R` |
| Maize extreme-rare strong additive | `run_smrf_extreme_rare_strong_additive_ic*.sh` | `08_run_smrf_replicate_extreme_rare_strong_additive.R` |
| Maize rare additive | `run_smrf_rare_additive_aces_array.sh` | `08_run_smrf_replicate_rare_additive.R` |
| Maize strong dominance | `run_smrf_strong_dominance_*` | `08_run_smrf_replicate_strong_dominance.R` |
| Maize strong dominance (4 QTN) | `run_smrf_strong_dominance_4_ic*.sh` | `08_run_smrf_replicate_strong_dominance_4.R` |
| Maize weak dominance | `run_smrf_secondary_array.sh`, `run_smrf_dominance_ic_array.sh` | `08_run_smrf_replicate_secondary.R` |
| Maize epistasis (and earlier scenarios, see notes) | `run_smrf_array.sh`, `run_smrf_ic_array.sh` | `08_run_smrf_replicate.R` |
| Maize combined | `run_smrf_combined_ic_*.sh` | `08_run_smrf_replicate_combined.R` |
| Cassava (MAF ≥ 0.005, matched architectures) | `run_smrf_cassava_MAF005plus_matched_*.sh`, `..._epistasis_lock.sh`, `..._combined_ADE_scavenger.sh` | `08_run_smrf_cassava_MAF005plus_matched_replicate_*.R` |
| Cassava LD windows | `run_smrf_cassava_MAF005plus_global_ld_*.sh` | `08_run_smrf_cassava_MAF005plus_global_ld_replicate.R` |
| Cassava null | `run_cassava_MAF005plus_null_FPR_Alex_scavenger.sh` | `12_run_cassava_MAF005plus_null_FPR_Alex.R` |
| GEMMA benchmark | `run_gemma_*.sh` | `docs/*_run_gemma_*.sh` |
| Permutation only | `run_perm_only_*.sh`, `run_perm1000_additive_aces.sh` | `09_run_perm_only_*.R` |

Scripts with `sorghum` in the name, `*_test*` and the earlier `08_run_smrf_cassava_*_ld_r2_*.R` and
`08_run_smrf_cassava_replicate_generic.R` runners are exploratory or superseded runs kept for completeness.

## Notes for reproducing

- `08_run_smrf_replicate.R` was edited in place between scenarios (its `scenario_name` and phenotype
  folder now point to epistasis). Check the settings block of a runner before reusing it.
- Settings as written in the runners:
  - Maize runners use `n_estimators = 50` trees and `max_depth = 10`, with 50 trees and B = 100 in the permutation test.
  - Cassava MAF005plus runners use 100 trees and `max_depth = 10`, with 100 trees and B = 100 in the permutation test.
- In the maize runners, `use_maf_filter = TRUE` keeps SNPs with `MAF <= maf_threshold` (a low-frequency
  marker subset), while the cassava runners keep SNPs with `MAF >= 0.005`.
- Paths assume the cluster project root `~/smrf_project` and an R library at `~/smrf_project/Rlibs`.
