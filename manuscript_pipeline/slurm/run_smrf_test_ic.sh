#!/bin/bash
#SBATCH --job-name=smrf_ic_test
#SBATCH --output=logs/smrf_ic_test_%j.out
#SBATCH --error=logs/smrf_ic_test_%j.err
#SBATCH --partition=IllinoisComputes
#SBATCH --account=alipka-ic
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G

module load R

cd ~/smrf_project

Rscript docs/08_run_smrf_replicate_ic_test.R 10 ~/smrf_project
