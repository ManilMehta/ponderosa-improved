"""
Positive control, step 5: the PONDEROSA folder PC_<POP>/ for one 1000 Genomes population.

    python ponderosa-improved/hive/positive_control/05_make_dataset.py --pop YRI \
        --classifier inputs/SAC_MEGA_sim_training.classif.pkl [--king pc_work/YRI/king.kin0]

People = everyone of that population who made it into the subset VCF. The FAM is BLIND (sex from the
pedigree, no parent links), so PONDEROSA is not given the answers. documented_relationships.tsv holds
the pedigree's PO / sibling / 2nd / 3rd order pairs among those people, read by 1kg_phase3/03_evaluate.py.
"""
import argparse, gzip, os
from pathlib import Path
import pandas as pd

LAB = "/quobyte/bmhenngrp/from-lssc0"
ap = argparse.ArgumentParser()
ap.add_argument("--pop", required=True)
ap.add_argument("--classifier", required=True)
ap.add_argument("--king")
ap.add_argument("--ped", default=f"{LAB}/reference/1000G_Phase3_hg37/1000G_Phase3_vcfs/all_chrom_vcfs/integrated_call_samples_v3.20200731.ALL.ped")
ap.add_argument("--min-total-ibd", type=float, default=50)
a = ap.parse_args()
W = Path("pc_work") / a.pop
out = Path(f"PC_{a.pop}"); out.mkdir(exist_ok=True)

with gzip.open(W / "vcf" / "chr22.vcf.gz", "rt") as f:
    samples = next(l for l in f if l.startswith("#CHROM")).rstrip("\n").split("\t")[9:]
S = set(samples)
doc = pd.read_csv(Path("pc_work/keep") / f"{a.pop}_documented.tsv", sep="\t", dtype=str)
doc = doc[doc.id1.isin(S) & doc.id2.isin(S)]
doc.to_csv(out / "documented_relationships.tsv", sep="\t", index=False)
print(f"{a.pop}: {len(S)} people in the subset; documented pairs among them: {doc.documented.value_counts().to_dict()}")
if doc.empty:
    print("WARNING: no documented relatives in this subset, so it is not a positive control.")

ped = pd.read_csv(a.ped, sep="\t", dtype=str).fillna("0")
ped.columns = [c.strip() for c in ped.columns]
sex = ped.drop_duplicates("Individual ID").set_index("Individual ID")["Gender"].to_dict()
fam = pd.DataFrame([(s, s, "0", "0", sex.get(s, "0") if sex.get(s) in ("1", "2") else "0", "-9") for s in samples])
fam.to_csv(out / f"pc_{a.pop.lower()}.fam", sep=" ", header=False, index=False)

def link(src, name):
    d = out / name
    if d.is_symlink() or d.exists():
        d.unlink()
    os.symlink(Path(src).resolve(), d)
n = 0
for c in range(1, 23):
    f = W / "ibd_masked" / f"pc.chr{c}.ibd.gz"
    if f.exists():
        link(f, f.name); n += 1
    link(W / "maps" / f"map.chr{c}.map", f"map.chr{c}.map")
link(a.classifier, "training.classif.pkl")
if a.king:
    link(a.king, f"pc_{a.pop.lower()}_king.kin0")
(out / "ponderosa.yaml").write_text(f"name: PC_{a.pop}\nibd_caller: hap-ibd\nmin_total_ibd: {a.min_total_ibd}\n")
print(f"IBD files linked: {n}/22.  Next: ponderosa run {out} --local")
if n < 22:
    raise SystemExit("Not all 22 chromosomes have IBD yet.")
