"""
Label every CAAPA freeze 3 sample with a population and write plink2 --keep lists.

    python ponderosa-improved/hive/caapa_f3/00_populations.py

Two sources of labels, because freeze 3 mixes two studies:
  * CAAPA samples   -> Population column of the CAAPA freeze 2B metadata
  * HG*/NA* samples -> Population column of the 1000 Genomes phase 3 pedigree
Writes f3_work/pops/<POP>.keep (plink2 --keep, one IID per line under a #IID header)
and f3_work/pops/sample_populations.tsv.  Reads only; nothing is modified.
"""
import argparse
from pathlib import Path
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--sample-list", default="/quobyte/bmhenngrp/from-lssc0/projects/macaques/Macaque_140/for_manil/sample_list.txt")
ap.add_argument("--caapa-meta", default="/quobyte/bmhenngrp/from-lssc0/data/genomes/2025_CAAPA_Freeze2B/CAAPA2_frz2_IDs_metadata_Oct2025_nodup.txt")
ap.add_argument("--kg-ped", default="/quobyte/bmhenngrp/from-lssc0/reference/1000G_Phase3_hg37/1000G_Phase3_vcfs/all_chrom_vcfs/integrated_call_samples_v3.20200731.ALL.ped")
ap.add_argument("--out", default="f3_work/pops")
a = ap.parse_args()
out = Path(a.out); out.mkdir(parents=True, exist_ok=True)

ids = Path(a.sample_list).read_text().split()
lab = {}

m = pd.read_csv(a.caapa_meta, sep=None, engine="python", dtype=str)
idcol = max(m.columns, key=lambda c: m[c].isin(ids).sum())
pcol = next((c for c in m.columns if c.lower() == "population"), None)
if pcol:
    for i, p in zip(m[idcol], m[pcol]):
        if i in set(ids) and isinstance(p, str) and p.strip():
            lab[i] = ("CAAPA", p.strip().replace(" ", "_"))
print(f"CAAPA metadata: ID column {idcol}, population column {pcol}, labelled {len(lab)}")

k = pd.read_csv(a.kg_ped, sep="\t", dtype=str).drop_duplicates("Individual ID")
n0 = len(lab)
for i, p in zip(k["Individual ID"], k["Population"]):
    if i in set(ids) and isinstance(p, str) and p.strip():
        lab[i] = ("1000G", p.strip())
print(f"1000 Genomes pedigree: labelled {len(lab) - n0} more")

rows = [(i, *lab.get(i, ("unknown", "unknown"))) for i in ids]
df = pd.DataFrame(rows, columns=["iid", "study", "population"])
df.to_csv(out / "sample_populations.tsv", sep="\t", index=False)

print(f"\n{len(df)} samples, {df.population.nunique()} populations, "
      f"{(df.population == 'unknown').sum()} unlabelled\n")
n = 0
for (study, pop), g in df[df.population != "unknown"].groupby(["study", "population"]):
    name = f"{study}_{pop}"
    (out / f"{name}.keep").write_text("#IID\n" + "\n".join(g.iid) + "\n")
    n += 1
print(f"wrote {n} keep lists to {out}/\n")
t = df[df.population != "unknown"].groupby(["study", "population"]).size().sort_values(ascending=False)
print(t.head(40).to_string())
