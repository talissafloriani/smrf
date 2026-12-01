#!/bin/bash
#SBATCH --job-name=cassava_MAF005plus_vcf
#SBATCH --partition=secondary
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --output=/u/talissa2/smrf_project/logs/cassava_MAF005plus_vcf_%j.out
#SBATCH --error=/u/talissa2/smrf_project/logs/cassava_MAF005plus_vcf_%j.err

set -euo pipefail

cd /u/talissa2/smrf_project

echo "Started: $(date)"
echo "Host: $(hostname)"

module load bcftools/1.22

echo "bcftools path:"
which bcftools
bcftools --version | head -2

mkdir -p cassava_project/data/MAF005plus

INVCF="cassava_project/data/Iragaba_GBS.with_contigs.vcf.gz"
OUTVCF="cassava_project/data/MAF005plus/cassava_Iragaba_MAF005plus_missing50.vcf.gz"

rm -f "$OUTVCF" "$OUTVCF.tbi"

echo "Input VCF: $INVCF"
echo "Output VCF: $OUTVCF"

if [ ! -f "$INVCF" ]; then
  echo "ERROR: missing input VCF: $INVCF"
  exit 1
fi

bcftools +fill-tags "$INVCF" -Ou -- -t MAF,F_MISSING | \
bcftools view \
  -m2 -M2 -v snps \
  -i 'MAF>=0.005 && F_MISSING<=0.5' \
  -Oz \
  -o "$OUTVCF"

bcftools index -t "$OUTVCF"

NVAR=$(bcftools view -H "$OUTVCF" | wc -l)

echo "Number of variants: $NVAR"

if [ "$NVAR" -le 29909 ]; then
  echo "WARNING: variant count is not larger than old rare-only panel."
  echo "Old rare-only panel had 29,909 variants."
fi

echo "Finished: $(date)"
