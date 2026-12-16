#!/bin/bash
# One 1000 Genomes phase 3 population, step 1: plink2 --keep to that population, then hap-IBD.
# The reference VCFs are only read. Chromosome 4's source file is corrupt and is skipped.
#   sbatch --array=1-22 --export=ALL,NAME=YRI ponderosa-improved/hive/kg_pops/01_ibd.sbatch
#SBATCH --job-name=kgp_ibd
#SBATCH --account=bmhenngrp
#SBATCH --partition=high
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=04:00:00
#SBATCH --output=logs/kgp_ibd_%A_%a.out
#SBATCH --error=logs/kgp_ibd_%A_%a.err
set -euo pipefail
P=${KG3_DIR:-/quobyte/bmhenngrp/from-lssc0/reference/1000G_Phase3_hg37/1000G_Phase3_vcfs/all_chrom_vcfs}
HAPIBD_JAR=${HAPIBD_JAR:-/quobyte/bmhenngrp/from-lssc0/projects/macaques/Macaque_140/hapIBD/hap-ibd.jar}
N=${NAME:?set NAME=YRI}
C=${SLURM_ARRAY_TASK_ID:?run as an array job (--array=1-22)}
if [[ $C -eq 4 ]]; then echo "chr4 skipped: the source file on HIVE is corrupt (gzip -t fails)"; exit 0; fi
W=kgp_work/$N; mkdir -p $W/vcf $W/ibd logs
module load plink2 2>/dev/null || module load plink/2 2>/dev/null || true
command -v plink2 >/dev/null || { echo "ERROR: plink2 not found"; exit 1; }
KEEP=kg_pops/$N.keep
VCF=$(ls $P/ALL.chr$C.*.genotypes.vcf.gz | head -1)
MAP=kgp_work/ref/maps/map.chr$C.map
[[ -f $KEEP && -f $VCF && -f $MAP ]] || { echo "ERROR: missing $KEEP, $VCF or $MAP"; exit 1; }
# keep only this population's samples, biallelic SNPs, MAF >= 0.05, within the map's range
RANGE=$(awk 'NR==1{s=$4} {e=$4} END{print s"-"e}' "$MAP")
echo "[$(date)] chr$C: plink2 --keep $N, map range $C:$RANGE"
plink2 --vcf "$VCF" --keep "$KEEP" --chr $C --from-bp ${RANGE%-*} --to-bp ${RANGE#*-} \
       --max-alleles 2 --snps-only just-acgt --set-all-var-ids '@:#' --rm-dup force-first \
       --maf 0.05 --export vcf bgz --threads ${SLURM_CPUS_PER_TASK:-2} --out $W/vcf/chr$C
# hap-IBD needs phase: stop loudly rather than produce silent nonsense.
# pipefail is off for these two: `head -1` and `grep -m1` exit early and SIGPIPE the zcat feeding them.
set +o pipefail
GT=$(zcat $W/vcf/chr$C.vcf.gz | grep -v '^#' | head -1 | cut -f10)
NSAMP=$(zcat $W/vcf/chr$C.vcf.gz | grep -m1 '^#CHROM' | cut -f10- | wc -w)
set -o pipefail
[[ "$GT" == *"|"* ]] || { echo "ERROR: plink2 wrote unphased genotypes ($GT). Re-extract with bcftools view -S instead."; exit 1; }
echo "chr$C samples: $NSAMP, SNVs: $(zcat $W/vcf/chr$C.vcf.gz | grep -vc '^#'), phase OK ($GT)"
echo "[$(date)] chr$C: hap-IBD"
java -Xmx10g -jar "$HAPIBD_JAR" gt=$W/vcf/chr$C.vcf.gz map="$MAP" \
     nthreads=${SLURM_CPUS_PER_TASK:-2} out=$W/ibd/kgp.chr$C > $W/ibd/kgp.chr$C.stdout
echo "[$(date)] chr$C: $(zcat $W/ibd/kgp.chr$C.ibd.gz | wc -l) IBD segments"
rm -f $W/vcf/chr$C.vcf.gz
