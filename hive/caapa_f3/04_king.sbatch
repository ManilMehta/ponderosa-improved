#!/bin/bash
# Step 4 (optional): KING kinship for one subpopulation, as an independent check. Needs plink2.
#   sbatch --export=ALL,NAME=HIMBA ponderosa-improved/hive/caapa_f3/04_king.sbatch
#SBATCH --job-name=f3_king
#SBATCH --account=bmhenngrp
#SBATCH --partition=high
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=logs/f3_king_%j.out
#SBATCH --error=logs/f3_king_%j.err
set -euo pipefail
cd /quobyte/bmhenngrp/$USER/ponderosa_v3_run
SRC=${F3_DIR:-/quobyte/bmhenngrp/from-lssc0/data/genomes/caapa_freeze3}
N=${NAME:?set NAME=HIMBA}
module load bcftools 2>/dev/null || true
module load plink2 2>/dev/null || module load plink/2 2>/dev/null || true
command -v plink2 >/dev/null || { echo "plink2 not found: skipping KING"; exit 0; }
T=f3_work/king_$N; mkdir -p $T
for c in $(seq 1 22); do
  bcftools view -S $N/ids.txt -Ou $SRC/20260518_Freeze3.BiallelicSNPs.nosingletons.shapeit5.chr$c.bcf | bcftools view -m2 -M2 -v snps \
    | bcftools view -q 0.05:minor -Ob -o $T/chr$c.bcf
done
bcftools concat -Ob -o $T/all.bcf $T/chr{1..22}.bcf && rm -f $T/chr*.bcf
plink2 --bcf $T/all.bcf --set-all-var-ids '@:#' --rm-dup force-first --make-king-table --king-table-filter 0.0221 \
       --threads 4 --out $T/king
cp $T/king.kin0 $N/${N,,}_king.kin0
echo "KING pairs (kinship >= 0.0221): $(($(wc -l < $T/king.kin0) - 1))"
