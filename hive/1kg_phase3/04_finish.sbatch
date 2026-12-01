#!/bin/bash
#SBATCH --job-name=kg3_finish
#SBATCH --account=bmhenngrp
#SBATCH --partition=high
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=06:00:00
#SBATCH --output=logs/kg3_finish_%j.out
#SBATCH --error=logs/kg3_finish_%j.err
# Build the KG_PHASE3 dataset from the 22 hap-IBD files, run PONDEROSA and compare with the pedigree.
set -euo pipefail
cd /quobyte/bmhenngrp/$USER/ponderosa_v3_run
source venv/bin/activate
H=ponderosa-improved/hive
N=$(ls kg3_work/ibd/kg3.chr*.ibd.gz | wc -l)
[[ $N -eq 22 ]] || { echo "Only $N/22 chromosome IBD files in kg3_work/ibd; stopping."; exit 1; }
python $H/1kg_phase3/02_make_dataset.py --classifier inputs/SAC_MEGA_sim_training.classif.pkl
ponderosa run KG_PHASE3 --local
python $H/1kg_phase3/03_evaluate.py KG_PHASE3 | tee KG_PHASE3/outputs/KG_PHASE3_evaluation.txt
