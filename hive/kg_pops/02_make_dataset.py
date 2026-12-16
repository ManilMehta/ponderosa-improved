"""
Build the PONDEROSA folder for one 1000 Genomes phase 3 population.

    python ponderosa-improved/hive/kg_pops/02_make_dataset.py --name YRI \
        --classifier inputs/SAC_MEGA_sim_training.classif.pkl

The FAM is blind: sexes from the pedigree, no parent links. documented_relationships.tsv holds
the pedigree's relationships between two people who are both in this population.
"""
import argparse, os, re
from pathlib import Path
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--name", required=True)
ap.add_argument("--classifier", required=True)
ap.add_argument("--ped", default="/quobyte/bmhenngrp/from-lssc0/reference/1000G_Phase3_hg37/1000G_Phase3_vcfs/all_chrom_vcfs/integrated_call_samples_v3.20200731.ALL.ped")
ap.add_argument("--min-total-ibd", type=float, default=50)
a = ap.parse_args()
out = Path(a.name); out.mkdir(exist_ok=True)
keep = [l.strip() for l in open(f"kg_pops/{a.name}.keep") if l.strip() and not l.startswith("#")]

ped = pd.read_csv(a.ped, sep="\t", dtype=str).fillna("0").drop_duplicates("Individual ID").set_index("Individual ID")
present = [s for s in keep if s in ped.index]
S = set(present)
print(f"{a.name}: {len(keep)} in the keep list, {len(present)} found in the pedigree")

ids = lambda c: [x for x in re.split(r"[,;\s]+", str(c)) if x and x != "0" and x in S]
order = {"PO": 0, "sibling": 1, "2nd": 2, "3rd": 3}
truth = {}
def add(x, y, rel):
    if x in S and y in S and x != y:
        k = tuple(sorted((x, y)))
        if k not in truth or order[rel] < order[truth[k]]:
            truth[k] = rel
for iid in present:
    r = ped.loc[iid]
    for p in (r.get("Paternal ID", "0"), r.get("Maternal ID", "0")):
        add(iid, p, "PO")
    for c in ids(r.get("Children", "0")):       add(iid, c, "PO")
    for s in ids(r.get("Siblings", "0")):       add(iid, s, "sibling")
    for s in ids(r.get("Second Order", "0")):   add(iid, s, "2nd")
    for s in ids(r.get("Third Order", "0")):    add(iid, s, "3rd")
tr = pd.DataFrame([(k[0], k[1], v) for k, v in truth.items()], columns=["id1", "id2", "documented"])
tr.to_csv(out / "documented_relationships.tsv", sep="\t", index=False)
print(f"documented relationships inside {a.name}: {len(tr)}")
print(tr.documented.value_counts().to_string() if len(tr) else "  (none: this is a false-positive test, not a recall test)")

fam = [(s, s, "0", "0", ped.loc[s, "Gender"] if s in ped.index and ped.loc[s, "Gender"] in ("1", "2") else "0", "-9")
       for s in present]
pd.DataFrame(fam).to_csv(out / f"{a.name.lower()}.fam", sep=" ", header=False, index=False)
print(f"FAM: {len(fam)} people, sexes known for {sum(f[4] != '0' for f in fam)}, no parent links")

def link(src, name):
    d = out / name
    if d.is_symlink() or d.exists():
        d.unlink()
    os.symlink(Path(src).resolve(), d)
n = 0
for c in range(1, 23):
    f = Path(f"kgp_work/{a.name}/ibd_masked/kgp.chr{c}.ibd.gz")
    if f.exists():
        link(f, f.name); n += 1
    m = Path(f"kgp_work/ref/maps/map.chr{c}.map")
    if m.exists():
        link(m, m.name)
link(a.classifier, "training.classif.pkl")
(out / "ponderosa.yaml").write_text(f"name: {a.name}\nibd_caller: hap-ibd\nmin_total_ibd: {a.min_total_ibd}\n")
print(f"IBD files linked: {n}/21 (chromosome 4 is corrupt on HIVE and omitted)")
