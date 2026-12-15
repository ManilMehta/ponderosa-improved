#!/bin/bash
# Steps 2-3 after the IBD array: build KG_CAAPA/, run PONDEROSA, compare with the pedigree.
#SBATCH --job-name=kgc_finish
#SBATCH --account=bmhenngrp
#SBATCH --partition=high
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=06:00:00
#SBATCH --output=logs/kgc_finish_%j.out
#SBATCH --error=logs/kgc_finish_%j.err
set -euo pipefail
cd /quobyte/bmhenngrp/$USER/ponderosa_v3_run
source venv/bin/activate
H=ponderosa-improved/hive
# drop IBD pile-ups (MHC, centromeres, inversions, segmental duplications); originals kept in kgc_work/ibd
python ponderosa-improved/hive/tools/mask_ibd_pileups.py --out-dir kgc_work/ibd_masked kgc_work/ibd/kgc.chr*.ibd.gz
python $H/1kg_caapa/02_make_dataset.py --classifier inputs/SAC_MEGA_sim_training.classif.pkl --ibd-dir kgc_work/ibd_masked
ponderosa run KG_CAAPA --local
python $H/1kg_phase3/03_evaluate.py KG_CAAPA | tee KG_CAAPA/outputs/KG_CAAPA_evaluation.txt
