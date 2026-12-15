#!/bin/bash
# One command for the shared part: IBD for all 3,248 people, then pile-up masking.
#   bash ponderosa-improved/hive/caapa_f3/run_ibd.sh
set -euo pipefail
cd /quobyte/bmhenngrp/$USER/ponderosa_v3_run
H=ponderosa-improved/hive
[[ -f kgc_work/ref/maps/map.chr22.map ]] || bash $H/1kg_caapa/00_maps.sh
A=$(sbatch --parsable --array=1-22 $H/caapa_f3/01_ibd.sbatch)
M=$(sbatch --parsable --dependency=afterok:$A $H/caapa_f3/02_mask.sbatch)
echo "IBD array: $A   masking: $M (starts after all 22 succeed)"
