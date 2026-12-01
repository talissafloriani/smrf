#!/bin/bash
set -euo pipefail

SCENARIO="cassava_MAF005plus_null_no_QTN"
REP=${1}

cd /u/talissa2/smrf_project

source ~/miniconda3/etc/profile.d/conda.sh 2>/dev/null || true
conda activate gemma_env

GEMMA=~/miniconda3/envs/gemma_env/bin/gemma

BFILE="gemma_runs/cassava/plink_MAF005plus/cassava_Iragaba_MAF005plus_missing50"
KFILE="gemma_runs/cassava/kinship_MAF005plus/cassava_Iragaba_MAF005plus_missing50_kinship.cXX.txt"

PHENO=$(printf "gemma_runs/cassava/phenotypes_MAF005plus_null/%s/%s_rep_%03d.phen" "$SCENARIO" "$SCENARIO" "$REP")

OUTDIR="gemma_runs/cassava/output_MAF005plus_null/${SCENARIO}"
OUTNAME=$(printf "%s_rep_%03d" "$SCENARIO" "$REP")

mkdir -p "$OUTDIR"

if [ -f "${OUTDIR}/${OUTNAME}.assoc.txt" ]; then
  echo "Already completed: ${OUTNAME}"
  exit 0
fi

echo "SCENARIO: $SCENARIO"
echo "REP: $REP"
echo "BFILE: $BFILE"
echo "KFILE: $KFILE"
echo "PHENO: $PHENO"
echo "OUTDIR: $OUTDIR"
echo "OUTNAME: $OUTNAME"

if [ ! -f "${BFILE}.bed" ]; then echo "Missing BED"; exit 1; fi
if [ ! -f "${KFILE}" ]; then echo "Missing KFILE"; exit 1; fi
if [ ! -f "${PHENO}" ]; then echo "Missing PHENO"; exit 1; fi

$GEMMA \
  -bfile "$BFILE" \
  -k "$KFILE" \
  -p "$PHENO" \
  -lmm 4 \
  -maf 0.005 \
  -miss 0.5 \
  -o "$OUTNAME" \
  -outdir "$OUTDIR"

echo "DONE: $OUTNAME"
