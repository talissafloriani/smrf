#!/bin/bash
#SBATCH --job-name=smrf_maize_wa_gld
#SBATCH --partition=secondary
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --array=1-100%10
#SBATCH --output=/u/talissa2/smrf_project/logs/smrf_maize_wa_global_ld_%x_%A_%a.out
#SBATCH --error=/u/talissa2/smrf_project/logs/smrf_maize_wa_global_ld_%x_%A_%a.err

cd /u/talissa2/smrf_project

echo "Job ID: ${SLURM_JOB_ID}"
echo "Array task ID: ${SLURM_ARRAY_TASK_ID}"
echo "LD_LABEL: ${LD_LABEL}"
echo "Started: $(date)"
echo "Host: $(hostname)"

SCENARIO="scenario_weak_additive_global_ld_${LD_LABEL}"
REP_PAD=$(printf "%03d" ${SLURM_ARRAY_TASK_ID})
OUTDIR="results/${SCENARIO}/rep_${REP_PAD}"

if [ -f "${OUTDIR}/DONE.txt" ]; then
  echo "Already completed: ${OUTDIR}/DONE.txt"
  exit 0
fi

Rscript docs/08_run_smrf_replicate_weak_additive_global_ld_auto.R ${SLURM_ARRAY_TASK_ID} ${LD_LABEL}

echo "Finished: $(date)"
