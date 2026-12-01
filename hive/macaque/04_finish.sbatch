#!/bin/bash
#SBATCH --job-name=mac_finish
#SBATCH --account=bmhenngrp
#SBATCH --partition=high
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --output=logs/mac_finish_%j.out
#SBATCH --error=logs/mac_finish_%j.err
# Retrain the macaque classifier with the calibrated phasing-switch-error rate, then rerun PONDEROSA.
set -euo pipefail
cd /quobyte/bmhenngrp/$USER/ponderosa_v3_run
source venv/bin/activate
export HAPIBD_JAR=${HAPIBD_JAR:-/quobyte/bmhenngrp/from-lssc0/projects/macaques/Macaque_140/hapIBD/hap-ibd.jar}
export PEDSIM_DIR=${PEDSIM_DIR:-/quobyte/bmhenngrp/from-lssc0/data/snp-array/SAC_MEGA/sacmega_ponderosa_run_20260727/tools/ped-sim}
R=$(cat macaque_work/switch_rate.txt)
if [[ "$R" == 0 || "$R" == 0.0 ]]; then echo "calibrated rate is 0: first run stands"; exit 0; fi
[[ -d MACAQUE_140/outputs_v1_no_switch_errors ]] || cp -r MACAQUE_140/outputs MACAQUE_140/outputs_v1_no_switch_errors
SWITCH_PER_MB=$R bash ponderosa-improved/hive/macaque/02_train_simulation.sbatch
ponderosa run MACAQUE_140 --local
echo "retrained with $R switch errors per Mb" > MACAQUE_140/outputs/switch_rate_used.txt
