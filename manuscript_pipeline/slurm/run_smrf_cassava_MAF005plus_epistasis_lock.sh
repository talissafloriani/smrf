#!/bin/bash
#SBATCH --job-name=smrf_epi_MAF005plus_lock
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --array=1-100%20
#SBATCH --output=/u/talissa2/smrf_project/logs/smrf_epi_lock_%x_%A_%a.out
#SBATCH --error=/u/talissa2/smrf_project/logs/smrf_epi_lock_%x_%A_%a.err

set -euo pipefail

cd /u/talissa2/smrf_project

SCENARIO="cassava_MAF005plus_matched_epistasis"
REP_PAD=$(printf "%03d" ${SLURM_ARRAY_TASK_ID})
OUTDIR="cassava_project/results/${SCENARIO}/rep_${REP_PAD}"
LOCKDIR="cassava_project/results/${SCENARIO}/rep_${REP_PAD}.lock"

echo "SCENARIO: ${SCENARIO}"
echo "REP: ${SLURM_ARRAY_TASK_ID}"
echo "OUTDIR: ${OUTDIR}"
echo "LOCKDIR: ${LOCKDIR}"
echo "Started: $(date)"
echo "Host: $(hostname)"
echo "SLURM_JOB_ID: ${SLURM_JOB_ID}"

if [ -f "${OUTDIR}/DONE.txt" ]; then
  echo "Already completed: ${OUTDIR}/DONE.txt"
  exit 0
fi

if ! mkdir "${LOCKDIR}" 2>/dev/null; then
  echo "Another job already locked this replicate: ${LOCKDIR}"
  exit 0
fi

cleanup_lock() {
  rm -rf "${LOCKDIR}"
}
trap cleanup_lock EXIT

Rscript docs/08_run_smrf_cassava_MAF005plus_matched_replicate_generic.R \
  ${SCENARIO} ${SLURM_ARRAY_TASK_ID}

echo "Finished: $(date)"
