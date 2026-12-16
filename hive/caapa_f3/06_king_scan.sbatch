#!/bin/bash
# Step A of the positive-control search: per-chromosome plink2 conversion of CAAPA freeze 3
# (common SNPs, thinned) so KING can run over all 3,248 people. Source .bcf files are only read.
#   sbatch --array=1-22 ponderosa-improved/hive/caapa_f3/06_king_scan.sbatch
#SBATCH --job-name=f3_pgen
#SBATCH --account=bmhenngrp
#SBATCH --partition=high
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=03:00:00
#SBATCH --output=logs/f3_pgen_%A_%a.out
#SBATCH --error=logs/f3_pgen_%A_%a.err
set -euo pipefail
SRC=${F3_DIR:-/quobyte/bmhenngrp/from-lssc0/data/genomes/caapa_freeze3}
C=${SLURM_ARRAY_TASK_ID:?run as an array job (--array=1-22)}
W=f3_work/king_all; mkdir -p $W logs
module load plink2 2>/dev/null || module load plink/2 2>/dev/null || true
command -v plink2 >/dev/null || { echo "ERROR: plink2 not found"; exit 1; }
# MAF >= 0.05 and >= 10 kb apart: ~300k SNPs genome-wide, ample for kinship and fast
plink2 --bcf $SRC/20260518_Freeze3.BiallelicSNPs.nosingletons.shapeit5.chr$C.bcf \
       --set-all-var-ids '@:#' --rm-dup force-first --snps-only just-acgt \
       --maf 0.05 --bp-space 10000 --make-pgen --threads ${SLURM_CPUS_PER_TASK:-2} --out $W/chr$C
echo "chr$C variants kept: $(grep -vc '^#' $W/chr$C.pvar)"
