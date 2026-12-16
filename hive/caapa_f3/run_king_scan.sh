#!/bin/bash
# One command: label populations, convert freeze 3 for plink2, run KING over everyone,
# and report which populations have close relatives.
#   bash ponderosa-improved/hive/caapa_f3/run_king_scan.sh
set -euo pipefail
cd /quobyte/bmhenngrp/$USER/ponderosa_v3_run
H=ponderosa-improved/hive/caapa_f3
for f in /etc/profile.d/lmod.sh /etc/profile.d/modules.sh /usr/share/lmod/lmod/init/bash; do [[ -f $f ]] && source $f && break; done
source venv/bin/activate
venv/bin/python $H/00_populations.py
A=$(sbatch --parsable --array=1-22 $H/06_king_scan.sbatch)
K=$(sbatch --parsable --dependency=afterok:$A $H/07_king_all.sbatch)
echo
echo "per-chromosome conversion: $A"
echo "KING over all 3,248 people:  $K"
echo "when it finishes:  cat f3_work/pops/relatives_by_population.tsv | column -t"
