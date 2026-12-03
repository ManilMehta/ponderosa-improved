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
python $H/1kg_caapa/02_make_dataset.py --classifier inputs/SAC_MEGA_sim_training.classif.pkl
ponderosa run KG_CAAPA --local
python $H/1kg_phase3/03_evaluate.py KG_CAAPA | tee KG_CAAPA/outputs/KG_CAAPA_evaluation.txt
