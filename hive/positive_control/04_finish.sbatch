#!/bin/bash
# Positive control, step 4 (after the IBD array): mask IBD pile-ups, KING with plink2, build PC_<POP>/
# with a BLIND FAM, run PONDEROSA, score it against the documented 1000 Genomes relationships.
#   sbatch --export=ALL,POP=YRI,BUILD=GRCh38 ponderosa-improved/hive/positive_control/04_finish.sbatch
#SBATCH --job-name=pc_finish
#SBATCH --account=bmhenngrp
#SBATCH --partition=high
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=03:00:00
#SBATCH --output=logs/pc_finish_%j.out
#SBATCH --error=logs/pc_finish_%j.err
set -euo pipefail
cd /quobyte/bmhenngrp/$USER/ponderosa_v3_run
for f in /etc/profile.d/lmod.sh /etc/profile.d/modules.sh /usr/share/lmod/lmod/init/bash; do [[ -f $f ]] && source $f && break; done
module load plink2 2>/dev/null || module load plink/2 2>/dev/null || true
module load bcftools 2>/dev/null || true
source venv/bin/activate
POP=${POP:?set POP=YRI}; BUILD=${BUILD:-$(awk '{print $NF}' pc_work/$POP/build.txt)}
H=ponderosa-improved/hive; W=pc_work/$POP
# 1) IBD pile-ups: a small population shows hotspots weakly, so reuse the regions found in all of
#    1000 Genomes when the build matches (GRCh38 from the 1kg_caapa run); otherwise find them here.
REG=kgc_work/ibd_masked/masked_regions.tsv
if [[ $BUILD == GRCh38 && -f $REG ]]; then
  python $H/tools/mask_ibd_pileups.py --regions $REG --out-dir $W/ibd_masked $W/ibd/pc.chr*.ibd.gz
else
  python $H/tools/mask_ibd_pileups.py --out-dir $W/ibd_masked $W/ibd/pc.chr*.ibd.gz
fi
# 2) KING kinship on the same SNPs, as an independent check
KIN=""
if command -v plink2 >/dev/null; then
  ls $W/vcf/chr{1..22}.vcf.gz > $W/vcf/list.txt
  if command -v bcftools >/dev/null; then
    bcftools concat -f $W/vcf/list.txt -Oz -o $W/vcf/all.vcf.gz
  else
    { zcat $W/vcf/chr1.vcf.gz; for c in $(seq 2 22); do zcat $W/vcf/chr$c.vcf.gz | grep -v '^#'; done; } | gzip -c > $W/vcf/all.vcf.gz
  fi
  plink2 --vcf $W/vcf/all.vcf.gz --make-king-table --king-table-filter 0.0221 --threads 4 --out $W/king
  KIN=$W/king.kin0
  echo "KING pairs (kinship >= 0.0221): $(($(wc -l < $KIN) - 1))"
else
  echo "plink2 not found: no KING check"
fi
# 3) PONDEROSA folder, run, score
python $H/positive_control/05_make_dataset.py --pop $POP ${KIN:+--king $KIN} --classifier inputs/SAC_MEGA_sim_training.classif.pkl
ponderosa run PC_$POP --local
python $H/1kg_phase3/03_evaluate.py PC_$POP | tee PC_$POP/outputs/PC_${POP}_evaluation.txt
