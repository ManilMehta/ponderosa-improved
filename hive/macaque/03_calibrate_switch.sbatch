#!/bin/bash
# Macaque step 3 (optional): calibrate the phasing switch-error rate for simulation training.
#   sbatch ponderosa-improved/hive/macaque/03_calibrate_switch.sbatch
#SBATCH --job-name=mac_calibrate
#SBATCH --account=bmhenngrp
#SBATCH --partition=high
#SBATCH --cpus-per-task=4
#SBATCH --mem=28G
#SBATCH --time=03:00:00
#SBATCH --output=logs/mac_calibrate_%j.out
#SBATCH --error=logs/mac_calibrate_%j.err
set -euo pipefail
export HAPIBD_JAR=${HAPIBD_JAR:?set HAPIBD_JAR=/path/to/hap-ibd.jar}
source venv/bin/activate
python ponderosa-improved/hive/macaque/03_calibrate_switch.py "$@"
