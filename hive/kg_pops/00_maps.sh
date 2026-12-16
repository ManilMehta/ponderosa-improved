#!/bin/bash
# GRCh37 genetic maps for the 1000 Genomes phase 3 VCFs (chromosomes named 1..22, no "chr").
#   bash ponderosa-improved/hive/kg_pops/00_maps.sh
set -euo pipefail
W=kgp_work; mkdir -p $W/ref/maps $W/ref/raw logs
if [[ ! -f $W/ref/maps/.done ]]; then
  curl -fsSL --retry 3 -o $W/ref/plink.GRCh37.map.zip https://bochet.gcc.biostat.washington.edu/beagle/genetic_maps/plink.GRCh37.map.zip
  unzip -q -o $W/ref/plink.GRCh37.map.zip -d $W/ref/raw
  for c in $(seq 1 22); do
    f=$(find $W/ref/raw -type f \( -name "plink.chr$c.GRCh37.map" -o -name "*chr${c}.*map" \) | head -1)
    [[ -n "$f" ]] || { echo "ERROR: no GRCh37 map for chr$c; zip holds:"; find $W/ref/raw -type f | head; exit 1; }
    awk -v c="$c" 'BEGIN{OFS="\t"}{$1=c; print}' "$f" > $W/ref/maps/map.chr$c.map
  done
  touch $W/ref/maps/.done
fi
head -2 $W/ref/maps/map.chr1.map
awk '{l[$1]=$3} END{for(c in l) s+=l[c]; printf "GRCh37 map: %.0f cM over %d chromosomes\n", s, length(l)}' $W/ref/maps/map.chr*.map
