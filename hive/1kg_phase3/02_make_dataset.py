"""
1000 Genomes phase 3, step 2: build the PONDEROSA folder KG_PHASE3/ and the truth table.

    python ponderosa-improved/hive/1kg_phase3/02_make_dataset.py --classifier PATH.classif.pkl

Truth = relationships documented in integrated_call_samples_v3.20200731.ALL.ped between two
samples that are both in the phase 3 VCF: parent-offspring (Paternal/Maternal ID), siblings
(Siblings), second order and third order relatives.
"""
import argparse, gzip, os, re
from pathlib import Path
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--classifier", required=True)
ap.add_argument("--src", default="/quobyte/bmhenngrp/from-lssc0/reference/1000G_Phase3_hg37/1000G_Phase3_vcfs/all_chrom_vcfs")
ap.add_argument("--map", default="/quobyte/bmhenngrp/from-lssc0/data/snp-array/SAC_MEGA/genetic_hapibd.map")
ap.add_argument("--min-total-ibd", type=float, default=50)
ap.add_argument("--out", default="KG_PHASE3")
a = ap.parse_args()
src, out = Path(a.src), Path(a.out)
out.mkdir(exist_ok=True)

with gzip.open(src / "ALL.chr22.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz", "rt") as f:
    samples = next(l for l in f if l.startswith("#CHROM")).rstrip("\n").split("\t")[9:]
S = set(samples)

ped = pd.read_csv(src / "integrated_call_samples_v3.20200731.ALL.ped", sep="\t", dtype=str).fillna("0")
ped.columns = [c.strip() for c in ped.columns]
ped = ped.drop_duplicates("Individual ID").set_index("Individual ID")

def ids(cell):
    return [x for x in re.split(r"[,;\s]+", str(cell)) if x and x != "0" and x in S]

truth = {}
def add(a_, b_, rel):
    if a_ != b_ and a_ in S and b_ in S:
        k = tuple(sorted((a_, b_)))
        order = {"PO": 0, "sibling": 1, "2nd": 2, "3rd": 3}
        if k not in truth or order[rel] < order[truth[k]]:
            truth[k] = rel
for iid, r in ped.iterrows():
    if iid not in S:
        continue
    for p in (r.get("Paternal ID", "0"), r.get("Maternal ID", "0")):
        add(iid, p, "PO")
    for c in ids(r.get("Children", "0")):
        add(iid, c, "PO")
    for s in ids(r.get("Siblings", "0")):
        add(iid, s, "sibling")
    for s in ids(r.get("Second Order", "0")):
        add(iid, s, "2nd")
    for s in ids(r.get("Third Order", "0")):
        add(iid, s, "3rd")
tr = pd.DataFrame([(k[0], k[1], v) for k, v in truth.items()], columns=["id1", "id2", "documented"])
tr.to_csv(out / "documented_relationships.tsv", sep="\t", index=False)
print(f"Samples in VCF: {len(S)}; documented relationships between them: {len(tr)}")
print(tr.documented.value_counts().to_string())

# FAM: everyone in the VCF; parents only when also in the VCF; sex from the ped
fam = []
for s in samples:
    r = ped.loc[s] if s in ped.index else None
    fa = r["Paternal ID"] if r is not None and r["Paternal ID"] in S else "0"
    mo = r["Maternal ID"] if r is not None and r["Maternal ID"] in S else "0"
    sex = r["Gender"] if r is not None and r["Gender"] in ("1", "2") else "0"
    fam.append((r["Family ID"] if r is not None else s, s, fa, mo, sex, "-9"))
pd.DataFrame(fam).to_csv(out / "kg_phase3.fam", sep=" ", header=False, index=False)
print(f"FAM: {len(fam)} samples, {sum((f[2] != '0') + (f[3] != '0') for f in fam)} parent links within the release")

def link(srcf, name):
    d = out / name
    if d.is_symlink() or d.exists():
        d.unlink()
    os.symlink(Path(srcf).resolve(), d)
n = 0
for f in sorted(Path("kg3_work/ibd").glob("kg3.chr*.ibd.gz")):
    link(f, f.name); n += 1
link(a.map, "genetic_GRCh37.map")
link(a.classifier, "training.classif.pkl")
(out / "ponderosa.yaml").write_text(
    f"name: KG_PHASE3\nibd_caller: hap-ibd\nmin_total_ibd: {a.min_total_ibd}\n"
    "slurm: {mem: 64G, cpus: 4, time: \"08:00:00\"}\n")
print(f"IBD files linked: {n}/22.  Next: ponderosa run {out}")
