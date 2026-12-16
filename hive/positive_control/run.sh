#!/bin/bash
# Positive control, one command per population (run on the login node after 01_find.py):
#   bash ponderosa-improved/hive/positive_control/run.sh YRI            # best intact dataset from pc_work/candidates.tsv
#   bash ponderosa-improved/hive/positive_control/run.sh PJL '/path/file.chr{C}.vcf.gz'   # or name the dataset
# Writes genetic maps for the data's genome build, then submits: verify (22) -> plink2 --keep + hap-IBD (22)
# -> finish (mask, KING, PONDEROSA, score against the 1000 Genomes pedigree). Result: PC_<POP>/outputs/.
set -euo pipefail
cd /quobyte/bmhenngrp/$USER/ponderosa_v3_run
for f in /etc/profile.d/lmod.sh /etc/profile.d/modules.sh /usr/share/lmod/lmod/init/bash; do [[ -f $f ]] && source $f && break; done
module load bcftools 2>/dev/null || true
source venv/bin/activate
POP=${1:?population code, e.g. YRI}
H=ponderosa-improved/hive/positive_control
[[ -f pc_work/keep/$POP.keep ]] || { echo "ERROR: run 01_find.py --pops $POP first"; exit 1; }
SRC=${2:-$(python - "$POP" <<'PY'
import sys, pandas as pd
d = pd.read_csv("pc_work/candidates.tsv", sep="\t")
d = d[(d.population == sys.argv[1]) & d.usable & (d.relative_pairs > 0)]
print(d.iloc[0].pattern if len(d) else "")
PY
)}
[[ -n $SRC ]] || { echo "ERROR: no usable dataset with $POP relatives in pc_work/candidates.tsv"; exit 1; }
echo "$POP from: $SRC"
W=pc_work/$POP; mkdir -p $W/maps logs; echo "$SRC" > $W/source.txt

# genome build from the first chr22 position (GRCh38 chr22 data start near 10.5 Mb, GRCh37 near 16 Mb)
F22=${SRC//\{C\}/22}
if command -v bcftools >/dev/null; then POS=$(bcftools view -H "$F22" 2>/dev/null | head -1 | cut -f2 || true)
else POS=$(zcat "$F22" | grep -v '^#' | head -1 | cut -f2 || true); fi
[[ $POS =~ ^[0-9]+$ ]] || { echo "ERROR: cannot read $F22"; exit 1; }
if (( POS < 16000000 )); then BUILD=GRCh38; else BUILD=GRCh37; fi
echo "first chr22 SNP at $POS -> $BUILD" | tee $W/build.txt
R=pc_work/ref_$BUILD
if [[ ! -f $R/.done ]]; then
  mkdir -p $R
  curl -fsSL --retry 3 -o $R/plink.$BUILD.map.zip https://bochet.gcc.biostat.washington.edu/beagle/genetic_maps/plink.$BUILD.map.zip
  unzip -q -o $R/plink.$BUILD.map.zip -d $R/raw && touch $R/.done
fi
for c in $(seq 1 22); do
  f=$(find $R/raw -type f \( -name "plink.chr$c.$BUILD.map" -o -name "*chr${c}.*map" -o -name "*chr${c}_*map" \) | head -1)
  [[ -n $f ]] || { echo "ERROR: no chr$c map in $R/raw"; exit 1; }
  awk -v c=$c 'BEGIN{OFS="\t"}{$1=c; print}' "$f" > $W/maps/map.chr$c.map     # plain 1..22 naming
done

V=$(sbatch --parsable --array=1-22 --export=ALL,SRC="$SRC" $H/02_verify.sbatch)
I=$(sbatch --parsable --array=1-22 --dependency=afterok:$V --export=ALL,POP=$POP,SRC="$SRC" $H/03_subset_ibd.sbatch)
F=$(sbatch --parsable --dependency=afterok:$I --export=ALL,POP=$POP,BUILD=$BUILD $H/04_finish.sbatch)
echo "verify: $V   plink2 --keep + hap-IBD: $I   finish: $F"
echo "If verify fails, a chromosome is corrupt: cat pc_work/verify/*.txt, then pick the next dataset in pc_work/candidates.tsv."
echo "Check: squeue -u $USER ; ponderosa status PC_$POP"
