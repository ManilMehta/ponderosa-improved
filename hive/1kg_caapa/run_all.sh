#!/bin/bash
# One command: maps (here, on the login node), then the IBD array, then the finish job.
#   bash ponderosa-improved/hive/1kg_caapa/run_all.sh
set -euo pipefail
cd /quobyte/bmhenngrp/$USER/ponderosa_v3_run
H=ponderosa-improved/hive/1kg_caapa
bash $H/00_maps.sh
A=$(sbatch --parsable --array=1-22 $H/01_ibd.sbatch)
F=$(sbatch --parsable --dependency=afterok:$A $H/04_finish.sbatch)
echo "IBD array: $A (22 chromosomes, ~10-20 min each)"
echo "Finish job: $F (starts when all 22 succeed)"
echo "Check: squeue -u $USER ; ls kgc_work/ibd/*.ibd.gz | wc -l"
