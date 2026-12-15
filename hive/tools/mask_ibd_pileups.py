#!/usr/bin/env python
"""
Remove IBD segments that sit in pile-up regions (genomic windows where far more pairs share IBD
than anywhere else on the chromosome: MHC, centromeres, inversions, segmental duplications...).

    python mask_ibd_pileups.py --out-dir kgc_work/ibd_masked kgc_work/ibd/kgc.chr*.ibd.gz

For each hap-IBD file (one chromosome or several): coverage = number of segments (>= --min-cm cM)
overlapping each --bin-mb window. A window is flagged when its coverage exceeds --factor times the
chromosome's median window coverage. A segment is dropped only if at least --max-masked-frac of its
length (bp) lies in flagged windows, so a long, real segment that merely passes through a hotspot
(a parent and child share whole chromosomes) is kept intact.

Writes <out-dir>/<same file name> (input files are only read) and <out-dir>/masked_regions.tsv.
hap-IBD columns: id1 hap1 id2 hap2 chrom start end cM.
"""
import argparse, gzip
from pathlib import Path
import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("files", nargs="+", type=Path)
ap.add_argument("--out-dir", required=True, type=Path)
ap.add_argument("--bin-mb", type=float, default=1.0)
ap.add_argument("--factor", type=float, default=5.0)
ap.add_argument("--min-cm", type=float, default=3.0)
ap.add_argument("--max-masked-frac", type=float, default=0.5)
ap.add_argument("--regions", type=Path, help="masked_regions.tsv from an earlier run (chrom start end): use these "
                "regions instead of finding hotspots, e.g. for a small sample on the same genome build")
a = ap.parse_args()
a.out_dir.mkdir(parents=True, exist_ok=True)
B = int(a.bin_mb * 1e6)
regions, summary = [], []
given = pd.read_csv(a.regions, sep="\t") if a.regions else None

for f in a.files:
    out = a.out_dir / f.name
    if out.resolve() == f.resolve():
        raise SystemExit(f"Refusing to overwrite the input {f}")
    d = pd.read_csv(f, sep=r"\s+", header=None, dtype={0: str, 2: str, 4: str})
    if d.empty:
        d.to_csv(out, sep="\t", header=False, index=False, compression="gzip"); continue
    keep = np.ones(len(d), dtype=bool)
    for chrom, g in d.groupby(4):
        s, e, cm = g[5].to_numpy(), g[6].to_numpy(), g[7].to_numpy()
        nb = int(e.max() // B) + 1
        cov = np.zeros(nb + 1)
        big = cm >= a.min_cm
        np.add.at(cov, s[big] // B, 1); np.add.at(cov, e[big] // B + 1, -1)   # difference array
        cov = np.cumsum(cov)[:nb]
        med = np.median(cov[cov > 0]) if (cov > 0).any() else 0
        if given is not None:
            flag = np.zeros(nb, dtype=bool)
            for _, r in given[given.chrom.astype(str) == str(chrom)].iterrows():
                flag[int(r.start) // B: min(nb, int(np.ceil(r.end / B)))] = True
        else:
            flag = cov > a.factor * max(med, 1)
        # masked bp in each segment = overlap with flagged windows
        fb = np.flatnonzero(flag)
        masked = np.zeros(len(g))
        for b in fb:
            lo, hi = b * B, (b + 1) * B
            masked += np.clip(np.minimum(e, hi) - np.maximum(s, lo), 0, None)
        frac = masked / np.maximum(e - s, 1)
        drop = frac >= a.max_masked_frac
        keep[np.flatnonzero(d[4].to_numpy() == chrom)[drop]] = False
        # merge runs of flagged windows into regions for the report
        run = None
        for b in list(fb) + [None]:
            if run and (b is None or b != run[1] + 1):
                regions.append((chrom, run[0] * B, (run[1] + 1) * B, int(cov[run[0]:run[1] + 1].max()), int(med)))
                run = None
            if b is not None:
                run = [b, b] if run is None else [run[0], b]
        summary.append((chrom, len(g), int(drop.sum()), int(med), int(flag.sum())))
    d[keep].to_csv(out, sep="\t", header=False, index=False, compression="gzip")

r = pd.DataFrame(regions, columns=["chrom", "start", "end", "max_coverage", "chrom_median"])
r.to_csv(a.out_dir / "masked_regions.tsv", sep="\t", index=False)
s = pd.DataFrame(summary, columns=["chrom", "segments", "dropped", "median_cov_per_bin", "flagged_bins"])
s.to_csv(a.out_dir / "mask_summary.tsv", sep="\t", index=False)
print(s.to_string(index=False))
print(f"\nDropped {s.dropped.sum():,} of {s.segments.sum():,} segments; {len(r)} masked regions "
      f"({(r.end - r.start).sum() / 1e6:.0f} Mb) -> {a.out_dir}/masked_regions.tsv")
