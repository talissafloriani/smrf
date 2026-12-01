#!/bin/bash

set -euo pipefail

LD_TAG=$1
REP=$2

SCENARIO_OUT="cassava_weak_additive_ld_r2_${LD_TAG}"
PHENO_SCENARIO="cassava_weak_additive"

BFILE="gemma_runs/cassava/plink_ld_weak_additive/cassava_weak_additive_ld_r2_${LD_TAG}"
KFILE="gemma_runs/cassava/kinship/cassava_rare_MAF005_05_kinship.cXX.txt"
PHENO=$(printf "gemma_runs/cassava/phenotypes/%s/%s_rep_%03d.phen" "$PHENO_SCENARIO" "$PHENO_SCENARIO" "$REP")

OUTDIR="gemma_runs/cassava/output_ld_weak_additive/${SCENARIO_OUT}"
mkdir -p "$OUTDIR"

OUTNAME=$(printf "%s_rep_%03d" "$SCENARIO_OUT" "$REP")

gemma \
  -bfile "$BFILE" \
  -k "$KFILE" \
  -p "$PHENO" \
  -lmm 4 \
  -o "$OUTNAME"

mv "output/${OUTNAME}.assoc.txt" "$OUTDIR/"
mv "output/${OUTNAME}.log.txt" "$OUTDIR/" 2>/dev/null || true

echo "GEMMA weak additive LD GWAS completed successfully."
