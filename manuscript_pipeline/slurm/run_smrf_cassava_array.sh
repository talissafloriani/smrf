#!/bin/bash
#SBATCH --job-name=smrf_cassava
#SBATCH --partition=IllinoisComputes
#SBATCH --account=alipka-ic
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --array=1-100%5
#SBATCH --output=/u/talissa2/smrf_project/logs/smrf_cassava_%x_%A_%a.out
#SBATCH --error=/u/talissa2/smrf_project/logs/smrf_cassava_%x_%A_%a.err

cd /u/talissa2/smrf_project

echo "Job ID: ${SLURM_JOB_ID}"
echo "Array task ID: ${SLURM_ARRAY_TASK_ID}"
echo "Scenario: ${SCENARIO}"
echo "Started: $(date)"
echo "Host: $(hostname)"

Rscript docs/08_run_smrf_cassava_replicate_generic.R ${SCENARIO} ${SLURM_ARRAY_TASK_ID}

echo "Finished: $(date)"
