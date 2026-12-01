# Pilot run

Tests the three choices that could require rerunning the whole study, on one signal scenario
(maize epistasis, 20 replicates) and the null scenario (100 replicates):

| Variant | Split criterion | Stage 1 kernel |
|---|---|---|
| `baseline` | unweighted (as published) | VanRaden (as published) |
| `weighted` | size-weighted | VanRaden |
| `gaussian` | unweighted | Gaussian |
| `both` | size-weighted | Gaussian |

Every replicate runs the permutation test twice, once on all SNPs (as published) and once on
the FI > 0 SNPs only. It also saves split-count FI, impurity (MDI), permutation and conditional
permutation importance, the top SNP pairs by co-split, and timings.

## Running on the cluster

```bash
cd ~/smrf_project
git clone https://github.com/talissafloriani/SMRF.git    # uses R/ and revision/ from this repo
for v in baseline weighted gaussian both; do
  sbatch SMRF/revision/pilot/run_pilot_array.sh epistasis $v
  sbatch --array=1-100%20 SMRF/revision/pilot/run_pilot_array.sh null $v
done
```

Inputs are the same as the published runs: `precomputed/X_all.rds`, `Ames_Data/Ames_K.rel`
and the simulated phenotype files. Outputs go to `results/pilot/<scenario>/<variant>/rep_XXX/`.
Settings per scenario (trees, depth, MAF cutoff, permutations) are in `pilot_scenarios.csv` and
match the published maize runners.
