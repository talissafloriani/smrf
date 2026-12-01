#!/bin/bash
#SBATCH --job-name=precompute_geno
#SBATCH --output=logs/precompute_geno_%j.out
#SBATCH --error=logs/precompute_geno_%j.err
#SBATCH --partition=secondary
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=128G

module load R

cd ~/smrf_project

Rscript docs/00_precompute_genotype.R ~/smrf_project
