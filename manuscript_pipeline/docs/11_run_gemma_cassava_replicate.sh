#!/bin/bash

set -euo pipefail

SCENARIO=$1
REP=$2

BFILE="gemma_runs/cassava/plink/cassava_rare_MAF005_05"
KFILE="gemma_runs/cassava/kinship/cassava_rare_MAF005_05_kinship.cXX.txt"
PHENO=$(printf "gemma_runs/cassava/phenotypes/%s/%s_rep_%03d.phen" "$SCENARIO" "$SCENARIO" "$REP")

OUTDIR="gemma_runs/cassava/output/${SCENARIO}"
mkdir -p "$OUTDIR"

OUTNAME=$(printf "%s_rep_%03d" "$SCENARIO" "$REP")

echo "===================================="
echo "Running GEMMA cassava GWAS"
echo "Scenario: $SCENARIO"
echo "Rep: $REP"
echo "BFILE: $BFILE"
echo "KFILE: $KFILE"
echo "PHENO: $PHENO"
echo "OUTDIR: $OUTDIR"
echo "OUTNAME: $OUTNAME"
echo "===================================="

if [ ! -f "${BFILE}.bed" ]; then
  echo "Missing BED file: ${BFILE}.bed"
  exit 1
fi

if [ ! -f "$KFILE" ]; then
  echo "Missing kinship file: $KFILE"
  exit 1
fi

if [ ! -f "$PHENO" ]; then
  echo "Missing phenotype file: $PHENO"
  exit 1
fi

gemma \
  -bfile "$BFILE" \
  -k "$KFILE" \
  -p "$PHENO" \
  -lmm 4 \
  -o "$OUTNAME"

mv "output/${OUTNAME}.assoc.txt" "$OUTDIR/"
mv "output/${OUTNAME}.log.txt" "$OUTDIR/" 2>/dev/null || true

echo "GEMMA completed successfully."
