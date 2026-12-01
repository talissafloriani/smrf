#!/bin/bash
#SBATCH --job-name=smrf_sa_ld
#SBATCH --output=/u/talissa2/smrf_project/logs/smrf_sa_ld_%A_%a.out
#SBATCH --error=/u/talissa2/smrf_project/logs/smrf_sa_ld_%A_%a.err
#SBATCH --partition=secondary
#SBATCH --array=1-500%20
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=96G

module load R

cd ~/smrf_project
mkdir -p logs

TASK_ID=${SLURM_ARRAY_TASK_ID}

CONFIG_INDEX=$(( (TASK_ID - 1) / 100 + 1 ))
REP_ID=$(( (TASK_ID - 1) % 100 + 1 ))

echo "TASK_ID=${TASK_ID}"
echo "CONFIG_INDEX=${CONFIG_INDEX}"
echo "REP_ID=${REP_ID}"
echo "Started at: $(date)"
echo "Node: $(hostname)"

Rscript docs/08_run_smrf_replicate_strong_additive_ld_auto.R \
  ${REP_ID} \
  ~/smrf_project \
  ${CONFIG_INDEX}

echo "Finished at: $(date)"
