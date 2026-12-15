#!/bin/bash
# 1000 Genomes from CAAPA freeze 3 (SHAPEIT5-phased), step 0 (login node, small download):
# detect the genome build from the data and write one PLINK map per chromosome, named the
# way the VCFs name chromosomes. Source VCFs are only read.
#   bash ponderosa-improved/hive/1kg_caapa/00_maps.sh
set -euo pipefail
SRC=${KGC_DIR:-/quobyte/bmhenngrp/from-lssc0/projects/macaques/Macaque_140/for_manil}
W=kgc_work; mkdir -p $W/ref/maps $W/ibd logs
POS=$(zcat $SRC/1000_genomes_cappa_chr22.vcf.gz | grep -v "^#" | head -1 | cut -f2 || true)
CHR=$(zcat $SRC/1000_genomes_cappa_chr22.vcf.gz | grep -v "^#" | head -1 | cut -f1 || true)
# GRCh38 adds sequence to the start of chr22: variants begin near 10.5 Mb (GRCh37: ~16 Mb)
if (( POS < 16000000 )); then BUILD=GRCh38; else BUILD=GRCh37; fi
echo "first chr22 variant at $POS ($CHR naming) -> $BUILD" | tee $W/ref/build.txt
ZIP=$W/ref/plink.$BUILD.map.zip
if [[ ! -f $W/ref/maps/.done_$BUILD ]]; then
  curl -fsSL --retry 3 -o $ZIP https://bochet.gcc.biostat.washington.edu/beagle/genetic_maps/plink.$BUILD.map.zip
  unzip -q -o $ZIP -d $W/ref/raw
  for c in $(seq 1 22); do
    f=$(find $W/ref/raw -type f \( -name "plink.chr$c.$BUILD.map" -o -name "*chr${c}.*map" -o -name "*chr${c}_*map" \) | head -1)
    [[ -n "$f" ]] || { echo "ERROR: no map for chr$c in the zip; contents:"; find $W/ref/raw -type f | head; exit 1; }
    pre=""; [[ $CHR == chr* ]] && pre="chr"
    awk -v c="$pre$c" 'BEGIN{OFS="\t"}{$1=c; print}' "$f" > $W/ref/maps/map.chr$c.map
  done
  touch $W/ref/maps/.done_$BUILD
fi
head -2 $W/ref/maps/map.chr1.map
awk '{l[$1]=$3} END{for(c in l) s+=l[c]; printf "map length: %.0f cM over %d chromosomes\n", s, length(l)}' $W/ref/maps/map.chr*.map
echo "Step 0 done. Next: sbatch --array=1-22 ponderosa-improved/hive/1kg_caapa/01_ibd.sbatch"
