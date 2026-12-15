#!/bin/bash
# Bundle the results of all three datasets into one small archive to download.
#   cd /quobyte/bmhenngrp/$USER/ponderosa_v3_run && bash ponderosa-improved/hive/export_results.sh
set -uo pipefail
cd /quobyte/bmhenngrp/$USER/ponderosa_v3_run
E=ponderosa_results_export
rm -rf $E && mkdir -p $E
grab() {  # grab DEST_SUBDIR files...
  local d=$E/$1; shift; mkdir -p "$d"
  for f in "$@"; do [[ -e "$f" ]] && cp -L "$f" "$d/" 2>/dev/null; done
}
S=ponderosa_outputs
for run in SAC_Mega_Deduplicated SAC_Mega_Original; do
  grab sacmega/$run $S/$run/outputs/*validation_counts.tsv $S/$run/outputs/*prediction_vs_king.tsv \
       $S/$run/outputs/*close_relatives.tsv $S/$run/outputs/*missing_from_validation.tsv \
       $S/$run/outputs/*pedigree_summary.tsv $S/$run/outputs/*pedigrees.json $S/$run/outputs/*pedigrees.html \
       $S/$run/outputs/*duplicate_like_*.tsv $S/$run/outputs/*_pairs.txt $S/$run/removed_samples.txt $S/$run/ponderosa.yaml
done
K=KG_PHASE3/outputs
grab 1000genomes_phase3 $(ls -t logs/kg3_finish_*.out logs/kg3_finish_*.err 2>/dev/null | head -2) $K/KG_PHASE3_evaluation.txt $K/KG_PHASE3_vs_documented.tsv KG_PHASE3/documented_relationships.tsv \
     $K/KG_PHASE3_undocumented_close_calls.tsv $K/*pedigree_summary.tsv $K/*pedigrees.json $K/*pedigrees.html \
     $K/*duplicate_like_*.tsv $K/*validation_counts.tsv $K/*close_relatives.tsv KG_PHASE3/ponderosa.yaml
[[ -f $K/KG_PHASE3_pairs.txt ]] && awk -F'\t' 'NR==1 || $3=="1st" || $3=="2nd" || $3=="3rd"' $K/KG_PHASE3_pairs.txt > $E/1000genomes_phase3/KG_PHASE3_pairs_close.tsv
grep -h "IBD segments\|SNVs kept" logs/kg3_ibd_*.out 2>/dev/null > $E/1000genomes_phase3/ibd_per_chromosome.txt
K=KG_CAAPA/outputs
mkdir -p $E/1000genomes_caapa
grab 1000genomes_caapa $(ls -t logs/kgc_finish_*.out logs/kgc_finish_*.err 2>/dev/null | head -2) $K/KG_CAAPA_evaluation.txt $K/KG_CAAPA_vs_documented.tsv KG_CAAPA/documented_relationships.tsv \
     $K/KG_CAAPA_undocumented_close_calls.tsv $K/*pedigree_summary.tsv $K/*pedigrees.json $K/*pedigrees.html \
     $K/*duplicate_like_*.tsv KG_CAAPA/ponderosa.yaml kgc_work/ref/build.txt kgc_work/ibd_masked/masked_regions.tsv kgc_work/ibd_masked/mask_summary.tsv
[[ -f $K/KG_CAAPA_pairs.txt ]] && awk -F'\t' 'NR==1 || $3=="1st" || $3=="2nd" || $3=="3rd"' $K/KG_CAAPA_pairs.txt > $E/1000genomes_caapa/KG_CAAPA_pairs_close.tsv
grep -h "IBD segments\|SNVs kept" logs/kgc_ibd_*.out 2>/dev/null > $E/1000genomes_caapa/ibd_per_chromosome.txt
for v in outputs outputs_v1_no_switch_errors; do
  M=MACAQUE_140/$v
  grab macaque/$v $M/*validation_counts.tsv $M/*prediction_vs_king.tsv $M/*close_relatives.tsv \
       $M/*missing_from_validation.tsv $M/*pedigree_summary.tsv $M/*pedigrees.json $M/*pedigrees.html \
       $M/*duplicate_like_*.tsv $M/*_pairs.txt $M/switch_rate_used.txt
done
grab macaque/run_info macaque_work/map_scaling.txt macaque_work/switch_rate.txt macaque_work/*training_metadata.json \
     MACAQUE_140/ponderosa.yaml $(ls -t logs/mac_calibrate_*.out 2>/dev/null | head -1) \
     $(ls -t logs/mac_simtrain_*.out logs/mac_finish_*.out logs/mac_finish_*.err 2>/dev/null | head -3)
python - <<'PY' > $E/macaque/run_info/king_close_recall.txt 2>&1
import pandas as pd
from ponderosa.validation import read_king_table
k = read_king_table("MACAQUE_140/macaque140_king.kin0"); k["key"] = [tuple(sorted(x)) for x in zip(k.ID1, k.ID2)]
for v in ("outputs_v1_no_switch_errors", "outputs"):
    try: p = pd.read_csv(f"MACAQUE_140/{v}/MACAQUE_140_pairs.txt", sep="\t", dtype=str)
    except FileNotFoundError: continue
    p["key"] = [tuple(sorted(x)) for x in zip(p.id1, p.id2)]
    m = k.merge(p[["key", "degree", "pred_rel", "ibd1", "ibd2", "n"]], on="key", how="left")
    c = m[m.InfType.isin(["Dup/MZ", "PO", "FS", "2nd"])]
    print(f"== {v}\nKING close relatives: {c.InfType.value_counts().to_dict()}")
    print(pd.crosstab(c.InfType, c.pred_rel.fillna("not found")).to_string(), "\n")
PY
git -C ponderosa-improved log --oneline -1 > $E/ponderosa_version.txt
tar czf ponderosa_results_export.tar.gz $E
echo "Archive: $PWD/ponderosa_results_export.tar.gz ($(du -h ponderosa_results_export.tar.gz | cut -f1))"
find $E -type f | sed "s|$E/||" | sort
echo
echo "Download it on your laptop with:"
echo "  scp $USER@hive.hpc.ucdavis.edu:$PWD/ponderosa_results_export.tar.gz ."
