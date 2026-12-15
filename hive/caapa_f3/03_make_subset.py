"""
Step 3: a PONDEROSA folder for one subpopulation of CAAPA freeze 3.

    python ponderosa-improved/hive/caapa_f3/03_make_subset.py --name HIMBA --prefix HMB \
        --classifier inputs/SAC_MEGA_sim_training.classif.pkl

People: freeze 3 samples whose ID starts with --prefix (or listed in --ids). Sex comes from
--metadata when it has a sex column (else unknown). The FAM has no parent links. IBD files are the
masked ones for all 3,248 people; PONDEROSA keeps only pairs within the FAM.
"""
import argparse, os, subprocess
from pathlib import Path
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--name", required=True)
ap.add_argument("--prefix")
ap.add_argument("--ids", help="file with one sample ID per line")
ap.add_argument("--classifier", required=True)
ap.add_argument("--metadata", default="/quobyte/bmhenngrp/from-lssc0/data/genomes/2025_CAAPA_Freeze2B/CAAPA2_frz2_IDs_metadata_Oct2025_nodup.txt")
ap.add_argument("--src", default="/quobyte/bmhenngrp/from-lssc0/data/genomes/caapa_freeze3")
ap.add_argument("--min-total-ibd", type=float, default=50)
ap.add_argument("--sample-list", default="/quobyte/bmhenngrp/from-lssc0/projects/macaques/Macaque_140/for_manil/sample_list.txt")
a = ap.parse_args()
out = Path(a.name); out.mkdir(exist_ok=True)
bcf = Path(a.src) / "20260518_Freeze3.BiallelicSNPs.nosingletons.shapeit5.chr22.bcf"
import shutil
if shutil.which("bcftools"):
    allids = subprocess.run(["bcftools", "query", "-l", str(bcf)], capture_output=True, text=True, check=True).stdout.split()
else:   # bcftools not on PATH (e.g. `module` unavailable): freeze 3's sample list, identical to the BCF header
    allids = Path(a.sample_list).read_text().split()
    print(f"bcftools not on PATH: using {a.sample_list} ({len(allids)} samples)")
if a.ids:
    want = set(Path(a.ids).read_text().split())
    ids = [s for s in allids if s in want]
else:
    ids = [s for s in allids if s.startswith(a.prefix)]
print(f"{a.name}: {len(ids)} people")

sex = {}
if Path(a.metadata).exists():
    m = pd.read_csv(a.metadata, sep=None, engine="python", dtype=str)
    idcol = max(m.columns, key=lambda c: m[c].isin(ids).sum())
    scol = next((c for c in m.columns if c.lower() in ("sex", "gender", "reported_sex", "inferred_sex")), None)
    if scol and m[idcol].isin(ids).any():
        code = lambda v: "1" if str(v).strip().lower() in ("1", "m", "male") else "2" if str(v).strip().lower() in ("2", "f", "female") else "0"
        sex = {i: code(v) for i, v in zip(m[idcol], m[scol])}
    print(f"metadata: ID column {idcol}, sex column {scol}, matched {m[idcol].isin(ids).sum()}")
fam = pd.DataFrame([(i, i, "0", "0", sex.get(i, "0"), "-9") for i in ids])
fam.to_csv(out / f"{a.name.lower()}.fam", sep=" ", header=False, index=False)
(out / "ids.txt").write_text("\n".join(ids) + "\n")
print("sexes:", fam[4].map({"1": "male", "2": "female", "0": "unknown"}).value_counts().to_dict())

def link(srcf, name):
    d = out / name
    if d.is_symlink() or d.exists():
        d.unlink()
    os.symlink(Path(srcf).resolve(), d)
for c in range(1, 23):
    link(f"f3_work/{a.name}/ibd_masked/f3.chr{c}.ibd.gz", f"f3.chr{c}.ibd.gz")
    link(f"kgc_work/ref/maps/map.chr{c}.map", f"map.chr{c}.map")
link(a.classifier, "training.classif.pkl")
(out / "ponderosa.yaml").write_text(f"name: {a.name}\nibd_caller: hap-ibd\nmin_total_ibd: {a.min_total_ibd}\n")
print(f"Next: ponderosa run {out} --local")
