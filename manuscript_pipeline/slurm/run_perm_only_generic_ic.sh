#!/bin/bash
#SBATCH --job-name=perm_ic
#SBATCH --output=logs/perm_generic_ic_%A_%a.out
#SBATCH --error=logs/perm_generic_ic_%A_%a.err
#SBATCH --partition=IllinoisComputes
#SBATCH --account=alipka-ic
#SBATCH --array=1-1
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G

module load R

cd ~/smrf_project

mkdir -p logs

RESULTS_SUBDIR=$1
SCENARIO_LABEL=$2
MISSING_LIST=$3

REP_ID=$(sed -n "${SLURM_ARRAY_TASK_ID}p" ${MISSING_LIST})

echo "SLURM task ID: ${SLURM_ARRAY_TASK_ID}"
echo "Results subdir: ${RESULTS_SUBDIR}"
echo "Scenario label: ${SCENARIO_LABEL}"
echo "Missing list: ${MISSING_LIST}"
echo "Running replicate: ${REP_ID}"

Rscript docs/09_run_perm_only_generic.R \
  ${REP_ID} \
  ~/smrf_project \
  ${RESULTS_SUBDIR} \
  ${SCENARIO_LABEL}
