#!/bin/bash
#SBATCH --job-name=smrf_sdom
#SBATCH --output=logs/smrf_strong_dominance_aces_%A_%a.out
#SBATCH --error=logs/smrf_strong_dominance_aces_%A_%a.err
#SBATCH --partition=aces
#SBATCH --array=1-100%4
#SBATCH --time=7-00:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G

module load R

cd ~/smrf_project

mkdir -p logs

Rscript docs/08_run_smrf_replicate_strong_dominance.R ${SLURM_ARRAY_TASK_ID} ~/smrf_project
