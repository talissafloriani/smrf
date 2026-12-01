#!/bin/bash
#SBATCH --job-name=smrf_wadd
#SBATCH --output=logs/smrf_weak_additive_%A_%a.out
#SBATCH --error=logs/smrf_weak_additive_%A_%a.err
#SBATCH --partition=IllinoisComputes
#SBATCH --account=alipka-ic
#SBATCH --array=1-100%5
#SBATCH --time=3-00:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G

module load R

cd ~/smrf_project

mkdir -p logs

Rscript docs/08_run_smrf_replicate_weak_additive.R ${SLURM_ARRAY_TASK_ID} ~/smrf_project
