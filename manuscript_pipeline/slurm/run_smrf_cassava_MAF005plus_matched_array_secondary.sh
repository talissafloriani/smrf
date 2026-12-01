#!/bin/bash
#SBATCH --job-name=smrf_cass_MAF005plus
#SBATCH --partition=secondary
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --array=1-100%10
#SBATCH --output=/u/talissa2/smrf_project/logs/smrf_MAF005plus_%x_%A_%a.out
#SBATCH --error=/u/talissa2/smrf_project/logs/smrf_MAF005plus_%x_%A_%a.err

set -euo pipefail

cd /u/talissa2/smrf_project

REP_PAD=$(printf "%03d" ${SLURM_ARRAY_TASK_ID})
OUTDIR="cassava_project/results/${SCENARIO}/rep_${REP_PAD}"

echo "SCENARIO: ${SCENARIO}"
echo "REP: ${SLURM_ARRAY_TASK_ID}"
echo "OUTDIR: ${OUTDIR}"
echo "Started: $(date)"
echo "Host: $(hostname)"

if [ -f "${OUTDIR}/DONE.txt" ]; then
  echo "Already completed: ${OUTDIR}/DONE.txt"
  exit 0
fi

Rscript docs/08_run_smrf_cassava_MAF005plus_matched_replicate_generic.R \
  ${SCENARIO} ${SLURM_ARRAY_TASK_ID}

echo "Finished: $(date)"
