#!/bin/bash
# Step 1: hap-IBD per chromosome on the CAAPA-phased 1000 Genomes VCFs (read only).
# Keeps SNPs with MAF >= 0.05 (the data are already biallelic SNPs without singletons).
#   sbatch --array=1-22 ponderosa-improved/hive/1kg_caapa/01_ibd.sbatch
#SBATCH --job-name=kgc_ibd
#SBATCH --account=bmhenngrp
#SBATCH --partition=high
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=04:00:00
#SBATCH --output=logs/kgc_ibd_%A_%a.out
#SBATCH --error=logs/kgc_ibd_%A_%a.err
set -euo pipefail
SRC=${KGC_DIR:-/quobyte/bmhenngrp/from-lssc0/projects/macaques/Macaque_140/for_manil}
HAPIBD_JAR=${HAPIBD_JAR:-/quobyte/bmhenngrp/from-lssc0/projects/macaques/Macaque_140/hapIBD/hap-ibd.jar}
C=${SLURM_ARRAY_TASK_ID:?run as an array job (--array=1-22)}
W=kgc_work; mkdir -p $W/vcf $W/ibd logs
module load bcftools 2>/dev/null || true
command -v bcftools >/dev/null || { echo "ERROR: bcftools not found"; exit 1; }
VCF=$SRC/1000_genomes_cappa_chr$C.vcf.gz; MAP=$W/ref/maps/map.chr$C.map
[[ -f $VCF && -f $MAP ]] || { echo "ERROR: missing $VCF or $MAP (run 00_maps.sh first)"; exit 1; }
echo "[$(date)] chr$C: filtering"
# CAAPA freeze 3 contains some repeated records (same position and alleles); hap-IBD rejects
# duplicate markers, so keep only the first record at each position.
# Use only SNPs inside the genetic map's range: outside it (e.g. the first ~4 Mb of GRCh38 chr22)
# hap-IBD has to extrapolate cM positions, which produced tens of thousands of false long segments.
RANGE=$(awk 'NR==1{c=$1; s=$4} {e=$4} END{print c":"s"-"e}' "$MAP")
echo "chr$C: keeping SNPs within the map range $RANGE"
bcftools view -t "$RANGE" -m2 -M2 -v snps -q 0.05:minor -Ou "$VCF" \
  | bcftools norm -d all -Oz -o $W/vcf/chr$C.maf05.vcf.gz 2> $W/vcf/chr$C.norm.log
echo "chr$C SNVs kept: $(bcftools view -H $W/vcf/chr$C.maf05.vcf.gz | wc -l)  [norm: $(grep -i "lines" $W/vcf/chr$C.norm.log | tail -1)]"
echo "[$(date)] chr$C: hap-IBD"
java -Xmx10g -jar "$HAPIBD_JAR" gt=$W/vcf/chr$C.maf05.vcf.gz map="$MAP" \
     nthreads=${SLURM_CPUS_PER_TASK:-2} out=$W/ibd/kgc.chr$C > $W/ibd/kgc.chr$C.stdout
echo "[$(date)] chr$C: $(zcat $W/ibd/kgc.chr$C.ibd.gz | wc -l) IBD segments"
rm -f $W/vcf/chr$C.maf05.vcf.gz
