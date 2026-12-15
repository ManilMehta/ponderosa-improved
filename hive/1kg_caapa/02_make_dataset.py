"""
Step 2: build the PONDEROSA folder KG_CAAPA/ and the truth table.

    python ponderosa-improved/hive/1kg_caapa/02_make_dataset.py --classifier inputs/SAC_MEGA_sim_training.classif.pkl

Truth = relationships in the 1000 Genomes pedigree (integrated_call_samples_v3.20200731.ALL.ped)
between two people who are both in these VCFs: parent-offspring, siblings, 2nd and 3rd order.
The FAM is BLIND: sexes from the pedigree, but no parent links, so PONDEROSA is not given the answers.
"""
import argparse, gzip, os, re
from pathlib import Path
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--classifier", required=True)
ap.add_argument("--src", default="/quobyte/bmhenngrp/from-lssc0/projects/macaques/Macaque_140/for_manil")
ap.add_argument("--ped", default="/quobyte/bmhenngrp/from-lssc0/reference/1000G_Phase3_hg37/1000G_Phase3_vcfs/all_chrom_vcfs/integrated_call_samples_v3.20200731.ALL.ped")
ap.add_argument("--min-total-ibd", type=float, default=50)
ap.add_argument("--out", default="KG_CAAPA")
ap.add_argument("--ibd-dir", default="kgc_work/ibd_masked", help="hap-IBD files to use (masked by default)")
a = ap.parse_args()
src, out = Path(a.src), Path(a.out)
out.mkdir(exist_ok=True)

with gzip.open(src / "1000_genomes_cappa_chr22.vcf.gz", "rt") as f:
    samples = next(l for l in f if l.startswith("#CHROM")).rstrip("\n").split("\t")[9:]
S = set(samples)

ped = pd.read_csv(a.ped, sep="\t", dtype=str).fillna("0")
ped.columns = [c.strip() for c in ped.columns]
ped = ped.drop_duplicates("Individual ID").set_index("Individual ID")
ids = lambda cell: [x for x in re.split(r"[,;\s]+", str(cell)) if x and x != "0" and x in S]
order = {"PO": 0, "sibling": 1, "2nd": 2, "3rd": 3}
truth = {}
def add(x, y, rel):
    if x != y and x in S and y in S:
        k = tuple(sorted((x, y)))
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
print(f"People in VCF: {len(S)} ({sum(s in ped.index for s in S)} in the pedigree file); documented relationships between them: {len(tr)}")
print(tr.documented.value_counts().to_string())

fam = []
for s in samples:
    r = ped.loc[s] if s in ped.index else None
    sex = r["Gender"] if r is not None and r["Gender"] in ("1", "2") else "0"
    fam.append((s, s, "0", "0", sex, "-9"))           # blind: no parent links
pd.DataFrame(fam).to_csv(out / "kg_caapa.fam", sep=" ", header=False, index=False)
print(f"FAM: {len(fam)} people, sexes known for {sum(f[4] != '0' for f in fam)}, no parent links (blind)")

def link(srcf, name):
    d = out / name
    if d.is_symlink() or d.exists():
        d.unlink()
    os.symlink(Path(srcf).resolve(), d)
n = 0
for c in range(1, 23):
    f = Path(a.ibd_dir) / f"kgc.chr{c}.ibd.gz"
    if f.exists():
        link(f, f.name); n += 1
    link(f"kgc_work/ref/maps/map.chr{c}.map", f"map.chr{c}.map")
link(a.classifier, "training.classif.pkl")
(out / "ponderosa.yaml").write_text(
    f"name: KG_CAAPA\nibd_caller: hap-ibd\nmin_total_ibd: {a.min_total_ibd}\n"
    "slurm: {mem: 48G, cpus: 4, time: \"06:00:00\"}\n")
print(f"IBD files linked: {n}/22.  Next: ponderosa run {out}")
if n < 22:
    raise SystemExit("Not all 22 chromosomes have IBD yet.")
