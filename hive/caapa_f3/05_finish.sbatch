#!/bin/bash
# After the IBD array for one subpopulation: mask IBD with the GRCh38 hotspots found in 1000 Genomes,
# compute KING (if plink2 exists), run PONDEROSA.
#   sbatch --export=ALL,NAME=HIMBA ponderosa-improved/hive/caapa_f3/05_finish.sbatch
#SBATCH --job-name=f3_finish
#SBATCH --account=bmhenngrp
#SBATCH --partition=high
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=03:00:00
#SBATCH --output=logs/f3_finish_%j.out
#SBATCH --error=logs/f3_finish_%j.err
set -euo pipefail
cd /quobyte/bmhenngrp/$USER/ponderosa_v3_run
source venv/bin/activate
N=${NAME:?set NAME=HIMBA}
H=ponderosa-improved/hive
python $H/tools/mask_ibd_pileups.py --regions kgc_work/ibd_masked/masked_regions.tsv \
       --out-dir f3_work/$N/ibd_masked f3_work/$N/ibd/f3.chr*.ibd.gz
bash $H/caapa_f3/04_king.sbatch || echo "KING step failed; PONDEROSA runs without it"
ponderosa run $N --local
