#!/bin/bash
# Step 2: mask IBD pile-ups across all 3,248 people (more people = clearer hotspots).
#SBATCH --job-name=f3_mask
#SBATCH --account=bmhenngrp
#SBATCH --partition=high
#SBATCH --cpus-per-task=2
#SBATCH --mem=48G
#SBATCH --time=02:00:00
#SBATCH --output=logs/f3_mask_%j.out
#SBATCH --error=logs/f3_mask_%j.err
set -euo pipefail
cd /quobyte/bmhenngrp/$USER/ponderosa_v3_run
source venv/bin/activate
python ponderosa-improved/hive/tools/mask_ibd_pileups.py --out-dir f3_work/ibd_masked f3_work/ibd/f3.chr*.ibd.gz
