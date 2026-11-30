#!/bin/bash
# IBD-calling contract for `ponderosa simulate` (macaque): reads WORKSPACE/simulation.vcf(.gz),
# writes WORKSPACE/simulation.ibd.gz and WORKSPACE/genetic.map (same map as the real data).
set -euo pipefail
dirpath=${1:?workspace}
prefix=$dirpath/simulation
vcf=$( [[ -f $prefix.vcf.gz ]] && echo $prefix.vcf.gz || echo $prefix.vcf )
MAP=${MACAQUE_PLINK_MAP:?set MACAQUE_PLINK_MAP}
cp "$MAP" "$dirpath/genetic.map"
# Optional: add phasing switch errors so simulated IBD is fragmented like the real data
# (rate from 03_calibrate_switch.py). Ped-sim output is otherwise perfectly phased.
if [[ -n "${SWITCH_PER_MB:-}" && "${SWITCH_PER_MB}" != "0" ]]; then
    python -m ponderosa.simulation.phase_noise "$vcf" "$prefix.noisy.vcf.gz" \
        --switch-per-mb "$SWITCH_PER_MB" --seed "${SWITCH_SEED:-1}"
    vcf="$prefix.noisy.vcf.gz"
fi
java -Xmx${MEM_GB:-28}g -jar "${HAPIBD_JAR:?set HAPIBD_JAR}" gt="$vcf" map="$dirpath/genetic.map" \
     nthreads=${SLURM_CPUS_PER_TASK:-8} out="$prefix" > "$dirpath/hapibd.stdout" 2>&1
