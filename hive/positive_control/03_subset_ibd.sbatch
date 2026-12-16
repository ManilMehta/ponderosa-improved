#!/bin/bash
# Positive control, step 3: PLINK 2 --keep one population, then hap-IBD, one chromosome per task.
#   sbatch --array=1-22 --export=ALL,POP=YRI,SRC='/path/file.chr{C}.vcf.gz' ponderosa-improved/hive/positive_control/03_subset_ibd.sbatch
# (run.sh does this for you). Source files are only read. Same filters as hive/1kg_caapa:
# biallelic ACGT SNPs, MAF >= 0.05 within the population, duplicate positions dropped, only SNPs
# inside the genetic map's range. Phase is kept (plink2 stores and re-exports phased genotypes).
#SBATCH --job-name=pc_ibd
#SBATCH --account=bmhenngrp
#SBATCH --partition=high
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=03:00:00
#SBATCH --output=logs/pc_ibd_%A_%a.out
#SBATCH --error=logs/pc_ibd_%A_%a.err
set -euo pipefail
cd /quobyte/bmhenngrp/$USER/ponderosa_v3_run
for f in /etc/profile.d/lmod.sh /etc/profile.d/modules.sh /usr/share/lmod/lmod/init/bash; do [[ -f $f ]] && source $f && break; done
module load plink2 2>/dev/null || module load plink/2 2>/dev/null || true
module load bcftools 2>/dev/null || true
command -v plink2 >/dev/null || { echo "ERROR: plink2 not found (module avail plink)"; exit 1; }
HAPIBD_JAR=${HAPIBD_JAR:-/quobyte/bmhenngrp/from-lssc0/projects/macaques/Macaque_140/hapIBD/hap-ibd.jar}
POP=${POP:?set POP=YRI}; SRC=${SRC:?set SRC=pattern with {C}}
C=${SLURM_ARRAY_TASK_ID:?run as an array job (--array=1-22)}
W=pc_work/$POP; mkdir -p $W/vcf $W/ibd logs
F=${SRC//\{C\}/$C}; KEEP=pc_work/keep/$POP.keep; MAP=$W/maps/map.chr$C.map
[[ -f $F && -f $KEEP && -f $MAP ]] || { echo "ERROR: missing $F, $KEEP or $MAP (run 01_find.py and run.sh)"; exit 1; }
case $F in *.bcf) IN=(--bcf "$F");; *.pgen) IN=(--pfile "${F%.pgen}");; *.bed) IN=(--bfile "${F%.bed}");; *) IN=(--vcf "$F");; esac
CHRNAME=$(awk 'NR==1{print $1}' $MAP); FROM=$(awk 'NR==1{print $4}' $MAP); TO=$(awk '{e=$4} END{print e}' $MAP)
OUTCHR=MT; [[ $CHRNAME == chr* ]] && OUTCHR=chrM          # name chromosomes like the map does
echo "[$(date)] chr$C: plink2 --keep $KEEP ($(wc -l < $KEEP) IDs) from $F, bp $FROM-$TO"
plink2 "${IN[@]}" --keep $KEEP --chr $C --from-bp $FROM --to-bp $TO \
       --snps-only just-acgt --max-alleles 2 --maf 0.05 \
       --set-all-var-ids '@:#:$r:$a' --new-id-max-allele-len 50 truncate --rm-dup exclude-all \
       --output-chr $OUTCHR --export vcf bgz id-paste=iid --threads ${SLURM_CPUS_PER_TASK:-2} \
       --out $W/vcf/chr$C > $W/vcf/chr$C.plink2.stdout
# a position seen twice with different alleles still upsets hap-IBD: keep the first record per position
zcat $W/vcf/chr$C.vcf.gz | awk -F'\t' '/^#/ {print; next} !s[$2]++' | gzip -c > $W/vcf/chr$C.dedup.vcf.gz
mv $W/vcf/chr$C.dedup.vcf.gz $W/vcf/chr$C.vcf.gz
echo "chr$C: $(grep -c . $KEEP) wanted, $(zcat $W/vcf/chr$C.vcf.gz | grep -m1 '^#CHROM' | cut -f10- | wc -w) kept, $(zcat $W/vcf/chr$C.vcf.gz | grep -vc '^#') SNPs"
echo "[$(date)] chr$C: hap-IBD"
java -Xmx10g -jar "$HAPIBD_JAR" gt=$W/vcf/chr$C.vcf.gz map="$MAP" \
     nthreads=${SLURM_CPUS_PER_TASK:-2} out=$W/ibd/pc.chr$C > $W/ibd/pc.chr$C.stdout
echo "[$(date)] chr$C: $(zcat $W/ibd/pc.chr$C.ibd.gz | wc -l) IBD segments"
# the subset VCF is kept (small) for the KING check in 04_finish.sbatch
