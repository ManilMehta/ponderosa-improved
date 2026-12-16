#!/bin/bash
# Steps 2-3 for one population: mask IBD pile-ups, run PONDEROSA, score against the pedigree.
#   sbatch --export=ALL,NAME=YRI ponderosa-improved/hive/kg_pops/03_finish.sbatch
#SBATCH --job-name=kgp_finish
#SBATCH --account=bmhenngrp
#SBATCH --partition=high
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=04:00:00
#SBATCH --output=logs/kgp_finish_%j.out
#SBATCH --error=logs/kgp_finish_%j.err
set -euo pipefail
cd /quobyte/bmhenngrp/$USER/ponderosa_v3_run
source venv/bin/activate
N=${NAME:?set NAME=YRI}
H=ponderosa-improved/hive
# hotspots are found from this population's own IBD (GRCh37, so the GRCh38 regions do not apply)
python $H/tools/mask_ibd_pileups.py --out-dir kgp_work/$N/ibd_masked kgp_work/$N/ibd/kgp.chr*.ibd.gz
python $H/kg_pops/02_make_dataset.py --name $N --classifier inputs/SAC_MEGA_sim_training.classif.pkl
ponderosa run $N --local
python $H/1kg_phase3/03_evaluate.py $N | tee $N/outputs/${N}_evaluation.txt
