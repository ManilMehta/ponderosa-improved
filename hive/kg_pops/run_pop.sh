#!/bin/bash
# One command for one 1000 Genomes phase 3 population.
#   bash ponderosa-improved/hive/kg_pops/run_pop.sh YRI
set -euo pipefail
cd /quobyte/bmhenngrp/$USER/ponderosa_v3_run
N=${1:?population code, e.g. YRI or PJL}
H=ponderosa-improved/hive/kg_pops
for f in /etc/profile.d/lmod.sh /etc/profile.d/modules.sh /usr/share/lmod/lmod/init/bash; do [[ -f $f ]] && source $f && break; done
source venv/bin/activate
[[ -f kg_pops/$N.keep ]] || { echo "ERROR: kg_pops/$N.keep not found"; exit 1; }
[[ -f kgp_work/ref/maps/.done ]] || bash $H/00_maps.sh
A=$(sbatch --parsable --array=1-22 --export=ALL,NAME=$N $H/01_ibd.sbatch)
F=$(sbatch --parsable --dependency=afterok:$A --export=ALL,NAME=$N $H/03_finish.sbatch)
echo "$N  IBD array: $A   finish (mask, PONDEROSA, evaluate): $F"
