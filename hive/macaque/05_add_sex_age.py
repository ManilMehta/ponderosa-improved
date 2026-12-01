#!/usr/bin/env python
"""Add each animal's sex and birth date to a PONDEROSA dataset folder, without touching existing files.

    python 05_add_sex_age.py --info macaque_sex_dob.tsv --dataset MACAQUE_140

--info: tab-separated with a header and columns id, sex (M/F), dob (YYYY-MM-DD).
Writes, inside the dataset folder:
  <name>_sex.fam   copy of the current FAM with column 5 set (1 = male, 2 = female, 0 = unknown)
  ages.txt         "id birth_year" with a decimal birth year (PONDEROSA turns years > 1000 into ages)
and points ponderosa.yaml at them (fam:, ages:). The current outputs/ is copied to
outputs_v3_switch_errors/ first, so the next `ponderosa run` is a new run that keeps the old one.
"""
import argparse, datetime as dt, re, shutil, sys
from pathlib import Path
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--info", required=True, type=Path)
ap.add_argument("--dataset", required=True, type=Path)
ap.add_argument("--keep-outputs-as", default="outputs_v3_switch_errors")
a = ap.parse_args()
ds = a.dataset
cfg = ds / "ponderosa.yaml"
text = cfg.read_text() if cfg.exists() else ""

m = re.search(r"^fam:\s*(\S+)", text, re.M)
fam = (ds / m.group(1)) if m and not Path(m.group(1)).is_absolute() else (Path(m.group(1)) if m else None)
if fam is None:
    fams = [p for p in ds.glob("*.fam") if not p.name.endswith("_sex.fam")]
    if len(fams) != 1:
        sys.exit(f"Expected one .fam in {ds}, found {[p.name for p in fams]}; add 'fam:' to ponderosa.yaml")
    fam = fams[0]

info = pd.read_csv(a.info, sep="\t", dtype=str)
info["sexcode"] = info.sex.str.upper().map({"M": "1", "F": "2"}).fillna("0")
dob = pd.to_datetime(info.dob, format="%Y-%m-%d", errors="coerce")
info["by"] = (dob.dt.year + (dob.dt.dayofyear - 1) / 365.25).round(3)
info = info.set_index("id")

f = pd.read_csv(fam, sep=r"\s+", header=None, dtype=str)
iid = f[1]
known = iid.isin(info.index)
print(f"FAM {fam.name}: {len(f)} animals, {known.sum()} found in {a.info.name}")
if (~known).any():
    print("  not in the info file (sex stays unknown, no age):", ", ".join(iid[~known]))
f[4] = [info.sexcode.get(x, "0") for x in iid]
print("  sexes:", f[4].map({"1": "male", "2": "female", "0": "unknown"}).value_counts().to_dict())

out_fam = ds / (fam.stem.removesuffix("_sex") + "_sex.fam")
f.to_csv(out_fam, sep=" ", header=False, index=False)
ages = pd.DataFrame({"iid": iid[known], "by": [info.by[x] for x in iid[known]]}).dropna()
(ds / "ages.txt").write_text("".join(f"{i} {b}\n" for i, b in zip(ages.iid, ages.by)))
print(f"Wrote {out_fam.name} and ages.txt ({len(ages)} birth dates)")

out, keep = ds / "outputs", ds / a.keep_outputs_as
if out.exists() and not keep.exists():
    shutil.copytree(out, keep)
    print(f"Copied outputs/ -> {keep.name}/ (run 3 kept)")

def setkey(t, k, v):
    return re.sub(rf"^{k}:.*$", f"{k}: {v}", t, flags=re.M) if re.search(rf"^{k}:", t, re.M) else t.rstrip("\n") + f"\n{k}: {v}\n"
if cfg.exists() and not (ds / "ponderosa.yaml.before_sex_age").exists():
    shutil.copy(cfg, ds / "ponderosa.yaml.before_sex_age")
text = setkey(setkey(text, "fam", out_fam.name), "ages", "ages.txt")
cfg.write_text(text)
print("ponderosa.yaml now:\n" + text)
