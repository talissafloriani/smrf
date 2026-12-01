#!/bin/bash
#SBATCH --job-name=smrf_null
#SBATCH --output=/u/talissa2/smrf_project/logs/smrf_null_scavenger_%A_%a.out
#SBATCH --error=/u/talissa2/smrf_project/logs/smrf_null_scavenger_%A_%a.err
#SBATCH --partition=scavenger
#SBATCH --array=1-100%30
#SBATCH --time=1-00:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=96G

module load R

cd ~/smrf_project
mkdir -p logs
mkdir -p results/scenario_null

REP_ID=${SLURM_ARRAY_TASK_ID}

echo "Running scenario_null replicate: ${REP_ID}"
echo "Started at: $(date)"
echo "Node: $(hostname)"

Rscript docs/08_run_smrf_replicate_null.R ${REP_ID} ~/smrf_project

echo "Finished at: $(date)"
