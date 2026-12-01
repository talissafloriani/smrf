#!/bin/bash
#SBATCH --job-name=smrf_sdom4
#SBATCH --output=/u/talissa2/smrf_project/logs/smrf_strong_dominance_4_retry_%A_%a.out
#SBATCH --error=/u/talissa2/smrf_project/logs/smrf_strong_dominance_4_retry_%A_%a.err
#SBATCH --partition=IllinoisComputes
#SBATCH --account=alipka-ic
#SBATCH --array=1-100%4
#SBATCH --time=3-00:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=128G

module load R

cd ~/smrf_project
mkdir -p logs

REP_ID=${SLURM_ARRAY_TASK_ID}

echo "Running scenario_strong_dominance_4 replicate: ${REP_ID}"
echo "Started at: $(date)"

Rscript docs/08_run_smrf_replicate_strong_dominance_4.R ${REP_ID} ~/smrf_project

echo "Finished at: $(date)"
