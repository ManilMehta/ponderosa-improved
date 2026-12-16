#!/bin/bash
# Positive control, step 2: full corruption check of one dataset, one chromosome per task.
# Decompresses every record (a truncated or damaged block anywhere fails, e.g. the bad chr4 of the
# lab's phase 3 copy) and checks the file is phased. Writes pc_work/verify/<tag>.chr<C>.txt.
#   sbatch --array=1-22 --export=ALL,SRC='/path/file.chr{C}.vcf.gz' ponderosa-improved/hive/positive_control/02_verify.sbatch
#   then: cat pc_work/verify/*.txt   (22 lines saying OK = intact)
#SBATCH --job-name=pc_verify
#SBATCH --account=bmhenngrp
#SBATCH --partition=high
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=02:00:00
#SBATCH --output=logs/pc_verify_%A_%a.out
#SBATCH --error=logs/pc_verify_%A_%a.err
set -euo pipefail
cd /quobyte/bmhenngrp/$USER/ponderosa_v3_run
for f in /etc/profile.d/lmod.sh /etc/profile.d/modules.sh /usr/share/lmod/lmod/init/bash; do [[ -f $f ]] && source $f && break; done
module load bcftools 2>/dev/null || true
command -v bcftools >/dev/null || { echo "ERROR: bcftools not found"; exit 1; }
SRC=${SRC:?set SRC to the file pattern with {C}, from pc_work/candidates.tsv}
C=${SLURM_ARRAY_TASK_ID:?run as an array job (--array=1-22)}
F=${SRC//\{C\}/$C}
TAG=$(basename "${SRC//\{C\}/}" | tr -c 'A-Za-z0-9_\n' '_' | cut -c1-40)
mkdir -p pc_work/verify logs
R=pc_work/verify/$TAG.chr$C.txt
if [[ ! -s $F ]]; then echo "chr$C FAIL missing/empty $F" | tee $R; exit 1; fi
# 1) every compressed block decompresses (gzip -t works on BGZF; BCF is BGZF too)
if ! gzip -t "$F" 2> pc_work/verify/$TAG.chr$C.err; then
  echo "chr$C FAIL corrupt compression: $(head -c 200 pc_work/verify/$TAG.chr$C.err)" | tee $R; exit 1
fi
# 2) every record parses; count records and samples
N=$(bcftools view -H "$F" 2> pc_work/verify/$TAG.chr$C.err | wc -l)
if [[ -s pc_work/verify/$TAG.chr$C.err ]] && grep -qiE "error|fail|truncat" pc_work/verify/$TAG.chr$C.err; then
  echo "chr$C FAIL bcftools: $(head -c 200 pc_work/verify/$TAG.chr$C.err)" | tee $R; exit 1
fi
S=$(bcftools query -l "$F" | wc -l)
# 3) phased? (hap-IBD needs phased genotypes) - look at the first 2,000 records
PH=$(bcftools query -f '[%GT ]\n' "$F" 2>/dev/null | head -2000 | tr ' ' '\n' | grep -c '|' || true)
UN=$(bcftools query -f '[%GT ]\n' "$F" 2>/dev/null | head -2000 | tr ' ' '\n' | grep -c '/' || true)
P=phased; (( UN > PH )) && P="UNPHASED (hap-IBD needs phased data)"
echo "chr$C OK records=$N samples=$S $P" | tee $R
