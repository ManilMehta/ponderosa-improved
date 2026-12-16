#!/bin/bash
# Step B: merge the 22 chromosomes and run KING over all 3,248 people, then report which
# populations contain close relatives.
#   sbatch --dependency=afterok:<array> ponderosa-improved/hive/caapa_f3/07_king_all.sbatch
#SBATCH --job-name=f3_king_all
#SBATCH --account=bmhenngrp
#SBATCH --partition=high
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=06:00:00
#SBATCH --output=logs/f3_king_all_%j.out
#SBATCH --error=logs/f3_king_all_%j.err
set -euo pipefail
cd /quobyte/bmhenngrp/$USER/ponderosa_v3_run
module load plink2 2>/dev/null || module load plink/2 2>/dev/null || true
source venv/bin/activate
W=f3_work/king_all
ls $W/chr{1..22}.pgen >/dev/null
printf '%s\n' $W/chr{1..22} > $W/merge_list.txt
plink2 --pmerge-list $W/merge_list.txt --make-pgen --threads 8 --out $W/all
echo "merged variants: $(grep -vc '^#' $W/all.pvar), samples: $(grep -vc '^#' $W/all.psam)"
# kinship >= 0.0442 is 3rd degree and closer
plink2 --pfile $W/all --make-king-table --king-table-filter 0.0442 --threads 8 --out $W/king
echo "pairs at 3rd degree or closer: $(($(wc -l < $W/king.kin0) - 1))"
python ponderosa-improved/hive/caapa_f3/08_relatives_by_pop.py
