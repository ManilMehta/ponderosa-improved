#!/bin/bash
# One command for one subpopulation of CAAPA freeze 3:
#   bash ponderosa-improved/hive/caapa_f3/run_subset.sh HIMBA HMB
set -euo pipefail
cd /quobyte/bmhenngrp/$USER/ponderosa_v3_run
N=${1:?name, e.g. HIMBA}; P=${2:?ID prefix (HMB) or a keep list (f3_work/pops/1000G_YRI.keep)}
if [[ -f $P ]]; then SEL=(--ids "$P"); else SEL=(--prefix "$P"); fi
H=ponderosa-improved/hive
# make `module` available in a non-interactive shell (HIVE uses Lmod)
for f in /etc/profile.d/lmod.sh /etc/profile.d/modules.sh /usr/share/lmod/lmod/init/bash; do [[ -f $f ]] && source $f && break; done
module load bcftools 2>/dev/null || true
source venv/bin/activate          # after module loads, which can reset the environment
[[ -f kgc_work/ref/maps/map.chr22.map ]] || bash $H/1kg_caapa/00_maps.sh
[[ -f kgc_work/ibd_masked/masked_regions.tsv ]] || { echo "ERROR: need kgc_work/ibd_masked/masked_regions.tsv from the 1000 Genomes run"; exit 1; }
venv/bin/python $H/caapa_f3/03_make_subset.py --name $N "${SEL[@]}" --classifier inputs/SAC_MEGA_sim_training.classif.pkl
A=$(sbatch --parsable --array=1-22 --export=ALL,NAME=$N $H/caapa_f3/01_ibd.sbatch)
F=$(sbatch --parsable --dependency=afterok:$A --export=ALL,NAME=$N $H/caapa_f3/05_finish.sbatch)
echo "IBD array: $A   finish (mask, KING, PONDEROSA): $F"
