#!/bin/bash

set -euo pipefail

ARCH=$1
LD_TAG=$2
REP=$3

SCENARIO_OUT="cassava_${ARCH}_global_ld_r2_${LD_TAG}"
PHENO_SCENARIO="cassava_${ARCH}"

BFILE="gemma_runs/cassava/plink_global_ld/${SCENARIO_OUT}"
KFILE="gemma_runs/cassava/kinship/cassava_rare_MAF005_05_kinship.cXX.txt"
PHENO=$(printf "gemma_runs/cassava/phenotypes/%s/%s_rep_%03d.phen" "$PHENO_SCENARIO" "$PHENO_SCENARIO" "$REP")

OUTDIR="gemma_runs/cassava/output_global_ld_${ARCH}/${SCENARIO_OUT}"
mkdir -p "$OUTDIR"

OUTNAME=$(printf "%s_rep_%03d" "$SCENARIO_OUT" "$REP")

echo "===================================="
echo "Running GEMMA cassava global LD"
echo "ARCH: $ARCH"
echo "LD_TAG: $LD_TAG"
echo "REP: $REP"
echo "SCENARIO_OUT: $SCENARIO_OUT"
echo "BFILE: $BFILE"
echo "KFILE: $KFILE"
echo "PHENO: $PHENO"
echo "OUTDIR: $OUTDIR"
echo "OUTNAME: $OUTNAME"
echo "===================================="

if [ ! -f "${BFILE}.bed" ]; then
  echo "Missing BED: ${BFILE}.bed"
  exit 1
fi

if [ ! -f "${BFILE}.bim" ]; then
  echo "Missing BIM: ${BFILE}.bim"
  exit 1
fi

if [ ! -f "${BFILE}.fam" ]; then
  echo "Missing FAM: ${BFILE}.fam"
  exit 1
fi

if [ ! -f "$KFILE" ]; then
  echo "Missing KFILE: $KFILE"
  exit 1
fi

if [ ! -f "$PHENO" ]; then
  echo "Missing PHENO: $PHENO"
  exit 1
fi

if [ -f "${OUTDIR}/${OUTNAME}.assoc.txt" ]; then
  echo "Already completed: ${OUTDIR}/${OUTNAME}.assoc.txt"
  exit 0
fi

gemma \
  -bfile "$BFILE" \
  -k "$KFILE" \
  -p "$PHENO" \
  -lmm 4 \
  -maf 0.005 \
  -miss 0.5 \
  -o "$OUTNAME"

mv "output/${OUTNAME}.assoc.txt" "$OUTDIR/"
mv "output/${OUTNAME}.log.txt" "$OUTDIR/" 2>/dev/null || true

echo "Finished GEMMA cassava global LD."
