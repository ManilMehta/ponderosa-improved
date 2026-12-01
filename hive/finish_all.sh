#!/bin/bash
# Finish the 1000 Genomes phase 3 and macaque analyses with chained Slurm jobs.
#   cd /quobyte/bmhenngrp/$USER/ponderosa_v3_run && bash ponderosa-improved/hive/finish_all.sh
# Safe to rerun: steps that are already done are skipped.
set -uo pipefail
RUN=/quobyte/bmhenngrp/$USER/ponderosa_v3_run
cd "$RUN" && source venv/bin/activate
export HAPIBD_JAR=${HAPIBD_JAR:-/quobyte/bmhenngrp/from-lssc0/projects/macaques/Macaque_140/hapIBD/hap-ibd.jar}
export PEDSIM_DIR=${PEDSIM_DIR:-/quobyte/bmhenngrp/from-lssc0/data/snp-array/SAC_MEGA/sacmega_ponderosa_run_20260727/tools/ped-sim}
H=ponderosa-improved/hive
mkdir -p logs
jid() { awk '{print $NF}'; }

echo "== 1000 Genomes phase 3"
DEP=""
if [[ ! -s kg3_work/ibd/kg3.chr4.ibd.gz ]]; then
  F=$(ls kg3_work/src/ALL.chr4.*.vcf.gz 2>/dev/null | head -1)
  if [[ -n "$F" ]] && gzip -t "$F" 2>/dev/null; then
    J=$(KG3_DIR=$RUN/kg3_work/src sbatch --parsable --array=4 --cpus-per-task=2 --mem=8G --export=ALL $H/1kg_phase3/01_ibd.sbatch)
    echo "  chr4 IBD job: $J"; DEP="--dependency=afterok:$J"
  else
    echo "  STOP: chr4 source file missing or incomplete (kg3_work/src). Finish the download first."; KG_SKIP=1
  fi
else
  echo "  chr4 IBD already done"
fi
if [[ -z "${KG_SKIP:-}" ]]; then
  N=$(ls kg3_work/ibd/kg3.chr*.ibd.gz 2>/dev/null | wc -l)
  echo "  IBD files present: $N/22 (chr4 pending: ${DEP:+yes})"
  J=$(sbatch --parsable $DEP --job-name=kg3_finish --account=bmhenngrp --partition=high --cpus-per-task=4 --mem=48G \
       --time=06:00:00 --output=logs/kg3_finish_%j.out --error=logs/kg3_finish_%j.err --wrap="
    set -e; source venv/bin/activate
    python $H/1kg_phase3/02_make_dataset.py --classifier inputs/SAC_MEGA_sim_training.classif.pkl
    ponderosa run KG_PHASE3 --local
    python $H/1kg_phase3/03_evaluate.py KG_PHASE3 | tee KG_PHASE3/outputs/KG_PHASE3_evaluation.txt")
  echo "  dataset + PONDEROSA + evaluation job: $J"
fi

echo "== Macaques"
CAL=$(squeue -h -u $USER -n mac_calibrate -o %i | head -1)
if [[ -n "$CAL" ]]; then MDEP="--dependency=afterok:$CAL"; echo "  waiting for calibration job $CAL"
elif [[ -f macaque_work/switch_rate.txt ]]; then MDEP=""; echo "  calibrated switch rate: $(cat macaque_work/switch_rate.txt)/Mb"
else MDEP=""; echo "  no calibration result: retraining without switch errors is pointless; keeping the first macaque run"; MAC_SKIP=1; fi
if [[ -z "${MAC_SKIP:-}" ]]; then
  J=$(sbatch --parsable $MDEP --job-name=mac_finish --account=bmhenngrp --partition=high --cpus-per-task=8 --mem=32G \
       --time=06:00:00 --output=logs/mac_finish_%j.out --error=logs/mac_finish_%j.err --export=ALL --wrap="
    set -e; source venv/bin/activate
    R=\$(cat macaque_work/switch_rate.txt)
    if [[ \"\$R\" == 0 || \"\$R\" == 0.0 ]]; then echo 'calibrated rate is 0: first run stands'; exit 0; fi
    [[ -d MACAQUE_140/outputs_v1_no_switch_errors ]] || cp -r MACAQUE_140/outputs MACAQUE_140/outputs_v1_no_switch_errors
    SWITCH_PER_MB=\$R bash $H/macaque/02_train_simulation.sbatch
    ponderosa run MACAQUE_140 --local
    echo \"retrained with \$R switch errors per Mb\" > MACAQUE_140/outputs/switch_rate_used.txt")
  echo "  retrain (calibrated switch errors) + PONDEROSA job: $J"
fi
echo
echo "Check progress with: squeue -u \$USER   (logs/ kg3_finish_*, mac_finish_*)"
echo "When nothing is left in the queue: bash ponderosa-improved/hive/export_results.sh"
