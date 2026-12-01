#!/bin/bash
#SBATCH --job-name=smrf_sorg_SA
#SBATCH --partition=IllinoisComputes
#SBATCH --account=alipka-ic
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --array=1-100%20
#SBATCH --output=/u/talissa2/smrf_project/logs/smrf_sorg_SA_%A_%a.out
#SBATCH --error=/u/talissa2/smrf_project/logs/smrf_sorg_SA_%A_%a.err

cd ~/smrf_project

echo "Running sorghum strong additive"
echo "Job: ${SLURM_JOB_ID}"
echo "Task: ${SLURM_ARRAY_TASK_ID}"
echo "Started: $(date)"
echo "Node: $(hostname)"

Rscript docs/08_run_smrf_sorghum_replicate_generic.R sorghum_strong_additive ${SLURM_ARRAY_TASK_ID}

STATUS=$?

echo "Finished: $(date)"
echo "Status: ${STATUS}"
exit ${STATUS}
