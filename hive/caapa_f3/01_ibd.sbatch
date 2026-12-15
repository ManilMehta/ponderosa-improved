#!/bin/bash
# CAAPA freeze 3 (3,248 people, SHAPEIT5-phased, GRCh38), step 1: hap-IBD per chromosome.
# With NAME=HIMBA (and HIMBA/ids.txt from 03_make_subset.py) only those people are used, in f3_work/HIMBA.
# The lab's .bcf files are only read. Same fixes as hive/1kg_caapa: SNPs inside the map's range,
# MAF >= 0.05, duplicate records removed. Uses the GRCh38 maps from kgc_work/ref/maps.
#   sbatch --array=1-22 --export=ALL,NAME=HIMBA ponderosa-improved/hive/caapa_f3/01_ibd.sbatch
#SBATCH --job-name=f3_ibd
#SBATCH --account=bmhenngrp
#SBATCH --partition=high
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --output=logs/f3_ibd_%A_%a.out
#SBATCH --error=logs/f3_ibd_%A_%a.err
set -euo pipefail
SRC=${F3_DIR:-/quobyte/bmhenngrp/from-lssc0/data/genomes/caapa_freeze3}
HAPIBD_JAR=${HAPIBD_JAR:-/quobyte/bmhenngrp/from-lssc0/projects/macaques/Macaque_140/hapIBD/hap-ibd.jar}
C=${SLURM_ARRAY_TASK_ID:?run as an array job (--array=1-22)}
N=${NAME:-ALL}
W=f3_work/$N; mkdir -p $W/vcf $W/ibd logs
SEL=""; [[ $N != ALL ]] && { [[ -f $N/ids.txt ]] || { echo "ERROR: $N/ids.txt missing (run 03_make_subset.py)"; exit 1; }; SEL="-S $N/ids.txt"; }
module load bcftools 2>/dev/null || true
IN=$SRC/20260518_Freeze3.BiallelicSNPs.nosingletons.shapeit5.chr$C.bcf
MAP=kgc_work/ref/maps/map.chr$C.map
[[ -f $IN && -f $MAP ]] || { echo "ERROR: missing $IN or $MAP (run hive/1kg_caapa/00_maps.sh first)"; exit 1; }
RANGE=$(awk 'NR==1{c=$1; s=$4} {e=$4} END{print c":"s"-"e}' "$MAP")
echo "[$(date)] chr$C: filtering within $RANGE"
bcftools view -t "$RANGE" $SEL -Ou "$IN" | bcftools view -m2 -M2 -v snps -q 0.05:minor -Ou \
  | bcftools norm -d all -Oz -o $W/vcf/chr$C.maf05.vcf.gz 2> $W/vcf/chr$C.norm.log
echo "chr$C SNVs kept: $(bcftools view -H $W/vcf/chr$C.maf05.vcf.gz | wc -l)"
echo "[$(date)] chr$C: hap-IBD"
java -Xmx28g -jar "$HAPIBD_JAR" gt=$W/vcf/chr$C.maf05.vcf.gz map="$MAP" \
     nthreads=${SLURM_CPUS_PER_TASK:-4} out=$W/ibd/f3.chr$C > $W/ibd/f3.chr$C.stdout
echo "[$(date)] chr$C: $(zcat $W/ibd/f3.chr$C.ibd.gz | wc -l) IBD segments"
rm -f $W/vcf/chr$C.maf05.vcf.gz
