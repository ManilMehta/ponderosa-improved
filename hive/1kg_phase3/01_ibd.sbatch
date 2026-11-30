#!/bin/bash
# 1000 Genomes phase 3 (GRCh37, 2,504 samples), step 1: hap-IBD per chromosome.
# Reads the original VCFs (never modified), keeps biallelic SNPs with MAF >= 0.05,
# and calls IBD with the GRCh37 PLINK map used for SacMEGA.
#   sbatch --array=1-22 ponderosa-improved/hive/1kg_phase3/01_ibd.sbatch
#SBATCH --job-name=kg3_ibd
#SBATCH --account=bmhenngrp
#SBATCH --partition=high
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --output=logs/kg3_ibd_%A_%a.out
#SBATCH --error=logs/kg3_ibd_%A_%a.err
set -euo pipefail
SRC=${KG3_DIR:-/quobyte/bmhenngrp/from-lssc0/reference/1000G_Phase3_hg37/1000G_Phase3_vcfs/all_chrom_vcfs}
MAP=${KG3_MAP:-/quobyte/bmhenngrp/from-lssc0/data/snp-array/SAC_MEGA/genetic_hapibd.map}
HAPIBD_JAR=${HAPIBD_JAR:?set HAPIBD_JAR=/path/to/hap-ibd.jar}
C=${SLURM_ARRAY_TASK_ID:?run as an array job (--array=1-22)}
W=kg3_work; mkdir -p $W/vcf $W/ibd logs
module load bcftools 2>/dev/null || true
command -v bcftools >/dev/null || { echo "ERROR: bcftools not found"; exit 1; }
VCF=$SRC/ALL.chr${C}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz
[[ -f $VCF ]] || { echo "ERROR: missing $VCF"; exit 1; }
echo "[$(date)] chr$C: filtering"
bcftools view -m2 -M2 -v snps -q 0.05:minor -Oz -o $W/vcf/chr$C.maf05.vcf.gz "$VCF"
echo "chr$C SNVs kept: $(bcftools view -H $W/vcf/chr$C.maf05.vcf.gz | wc -l)"
echo "[$(date)] chr$C: hap-IBD"
java -Xmx28g -jar "$HAPIBD_JAR" gt=$W/vcf/chr$C.maf05.vcf.gz map="$MAP" \
     nthreads=${SLURM_CPUS_PER_TASK:-8} out=$W/ibd/kg3.chr$C > $W/ibd/kg3.chr$C.stdout
echo "[$(date)] chr$C: $(zcat $W/ibd/kg3.chr$C.ibd.gz | wc -l) IBD segments"
rm -f $W/vcf/chr$C.maf05.vcf.gz      # filtered copy no longer needed
