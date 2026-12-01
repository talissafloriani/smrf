#!/bin/bash
#SBATCH --job-name=smrf_ld_scav
#SBATCH --partition=scavenger
#SBATCH --array=1-100%30
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --output=/u/talissa2/smrf_project/logs/smrf_ld_MAF005plus_scav_%x_%A_%a.out
#SBATCH --error=/u/talissa2/smrf_project/logs/smrf_ld_MAF005plus_scav_%x_%A_%a.err

set -euo pipefail

cd /u/talissa2/smrf_project

if [ -z "${SCENARIO:-}" ]; then
  echo "Missing SCENARIO"
  exit 1
fi

if [ -z "${LD_LABEL:-}" ]; then
  echo "Missing LD_LABEL"
  exit 1
fi

REP=$(printf "%03d" ${SLURM_ARRAY_TASK_ID})

OUTDIR="cassava_project/results/global_ld_MAF005plus/${SCENARIO}/r2_${LD_LABEL}/rep_${REP}"
LOCKDIR="cassava_project/results/global_ld_MAF005plus/${SCENARIO}/r2_${LD_LABEL}/rep_${REP}.lock"

mkdir -p "$(dirname "${OUTDIR}")"

if [ -f "${OUTDIR}/DONE.txt" ]; then
  echo "Already completed: ${SCENARIO} r2_${LD_LABEL} rep_${REP}"
  exit 0
fi

if ! mkdir "${LOCKDIR}" 2>/dev/null; then
  echo "Another job already locked: ${SCENARIO} r2_${LD_LABEL} rep_${REP}"
  exit 0
fi

trap 'rm -rf "${LOCKDIR}"' EXIT

echo "SCENARIO: ${SCENARIO}"
echo "LD_LABEL: ${LD_LABEL}"
echo "REP: ${SLURM_ARRAY_TASK_ID}"
echo "OUTDIR: ${OUTDIR}"
echo "HOST: $(hostname)"
echo "DATE: $(date)"

Rscript docs/08_run_smrf_cassava_MAF005plus_global_ld_replicate.R \
  ${SCENARIO} ${SLURM_ARRAY_TASK_ID} ${LD_LABEL}

echo "DONE DATE: $(date)"
