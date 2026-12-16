"""
Positive control, step 1 (login node, read only): find a dataset on HIVE where 1000 Genomes
relatives of one population exist and are not corrupted, and write PLINK 2 --keep files.

    python ponderosa-improved/hive/positive_control/01_find.py --pops YRI PJL

What it does
1. Reads the 1000 Genomes pedigree (integrated_call_samples_v3.20200731.ALL.ped, 3,202 people,
   with a Population column) and writes pc_work/keep/<POP>.keep (one IID per line, for plink2 --keep)
   and pc_work/keep/<POP>_documented.tsv (parent-offspring, siblings, 2nd and 3rd order pairs).
2. Collects candidate genotype sets: the lab's known 1000 Genomes copies plus anything `find` turns up
   under --roots (per-chromosome VCF/BCF with "chr22" in the name, or whole-genome .pgen/.bed).
3. For each candidate: how many people of each population are in it, and how many documented relative
   pairs have BOTH people in it (that is the positive control size).
4. Quick corruption check of every chromosome file: exists, not empty, BGZF end-of-file block present
   (missing = truncated download/copy), index present, header readable. A full decompress of each
   chromosome is step 2 (02_verify.sbatch), because that is too heavy for the login node.

Output: pc_work/candidates.tsv (one row per dataset x population, best first) and a printed summary.
Nothing outside pc_work/ is written.
"""
import argparse, glob, gzip, os, re, shutil, subprocess, sys
from collections import defaultdict
from pathlib import Path
import pandas as pd

LAB = "/quobyte/bmhenngrp/from-lssc0"
KNOWN = [  # (label, pattern with {C} for the chromosome number)
    ("1000G_from_CAAPA_f3 (GRCh38, SHAPEIT5)", f"{LAB}/projects/macaques/Macaque_140/for_manil/1000_genomes_cappa_chr{{C}}.vcf.gz"),
    ("1000G_phase3_2504 (GRCh37)", f"{LAB}/reference/1000G_Phase3_hg37/1000G_Phase3_vcfs/all_chrom_vcfs/ALL.chr{{C}}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"),
    ("CAAPA_freeze3 (GRCh38, SHAPEIT5)", f"{LAB}/data/genomes/caapa_freeze3/20260518_Freeze3.BiallelicSNPs.nosingletons.shapeit5.chr{{C}}.bcf"),
]
BGZF_EOF = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--pops", nargs="+", default=["YRI", "PJL"], help="1000 Genomes population codes")
ap.add_argument("--ped", default=f"{LAB}/reference/1000G_Phase3_hg37/1000G_Phase3_vcfs/all_chrom_vcfs/integrated_call_samples_v3.20200731.ALL.ped")
ap.add_argument("--roots", nargs="*", default=[f"{LAB}/reference", f"{LAB}/data", f"{LAB}/projects", f"/quobyte/bmhenngrp/{os.environ.get('USER', '')}"],
                help="folders to search for more genotype sets ('--roots' with nothing = known sets only)")
ap.add_argument("--maxdepth", type=int, default=7)
ap.add_argument("--out", default="pc_work")
a = ap.parse_args()
out = Path(a.out); (out / "keep").mkdir(parents=True, exist_ok=True)
have_bcftools = shutil.which("bcftools") is not None

# ---------- 1. pedigree -> keep files and documented pairs ----------
ped_path = Path(a.ped)
if not ped_path.exists():
    hits = [p for r in a.roots for p in glob.glob(f"{r}/**/integrated_call_samples*.ped", recursive=True)]
    if not hits:
        sys.exit(f"ERROR: no 1000 Genomes pedigree at {a.ped}; pass --ped (it needs a Population column)")
    ped_path = Path(sorted(hits)[-1])
print(f"pedigree: {ped_path}")
ped = pd.read_csv(ped_path, sep="\t", dtype=str).fillna("0")
ped.columns = [c.strip() for c in ped.columns]
ped = ped.drop_duplicates("Individual ID").set_index("Individual ID")
split = lambda cell: [x for x in re.split(r"[,;\s]+", str(cell)) if x and x != "0"]
order = {"PO": 0, "sibling": 1, "2nd": 2, "3rd": 3}
pairs = {}
for iid, r in ped.iterrows():
    rels = [(p, "PO") for p in (r.get("Paternal ID", "0"), r.get("Maternal ID", "0")) if p != "0"]
    rels += [(x, "PO") for x in split(r.get("Children", "0"))]
    rels += [(x, "sibling") for x in split(r.get("Siblings", "0"))]
    rels += [(x, "2nd") for x in split(r.get("Second Order", "0"))]
    rels += [(x, "3rd") for x in split(r.get("Third Order", "0"))]
    for other, rel in rels:
        if other != iid and other in ped.index:
            k = tuple(sorted((iid, other)))
            if k not in pairs or order[rel] < order[pairs[k]]:
                pairs[k] = rel
pop_of = ped["Population"].to_dict()
for pop in a.pops:
    ids = sorted(i for i, p in pop_of.items() if p == pop)
    if not ids:
        sys.exit(f"ERROR: no one with Population == {pop} in {ped_path}")
    (out / "keep" / f"{pop}.keep").write_text("\n".join(ids) + "\n")
    doc = pd.DataFrame([(x, y, rel) for (x, y), rel in pairs.items() if pop_of.get(x) == pop and pop_of.get(y) == pop],
                       columns=["id1", "id2", "documented"])
    doc.to_csv(out / "keep" / f"{pop}_documented.tsv", sep="\t", index=False)
    print(f"{pop}: {len(ids)} people in the pedigree, documented pairs: {doc.documented.value_counts().to_dict()}")

# ---------- 2. candidate genotype sets ----------
cands = {pat: label for label, pat in KNOWN}
if a.roots:
    print(f"searching {', '.join(a.roots)} (maxdepth {a.maxdepth}) ...")
    expr = ["(", "-iname", "*chr22[._]*vcf.gz", "-o", "-iname", "*chr22[._]*.bcf", "-o", "-iname", "*.pgen", "-o", "-iname", "*.bed", ")"]
    for root in a.roots:
        if not Path(root).is_dir():
            continue
        r = subprocess.run(["find", root, "-maxdepth", str(a.maxdepth), "-type", "f", *expr], capture_output=True, text=True)
        for f in r.stdout.split():
            if f.endswith(".bed") and not Path(f[:-4] + ".bim").exists():
                continue   # a BED interval file, not PLINK genotypes
            pat = re.sub(r"chr22(?=[._])", "chr{C}", f) if "chr22" in Path(f).name else f
            cands.setdefault(pat, "found: " + str(Path(f).parent))

def samples_of(f):
    f = str(f)
    if f.endswith(".pgen"):
        psam = Path(f[:-5] + ".psam")
        if not psam.exists():
            return None
        d = pd.read_csv(psam, sep="\t", dtype=str)
        col = next(c for c in d.columns if c.lstrip("#") == "IID")
        return d[col].tolist()
    if f.endswith(".bed"):
        return pd.read_csv(f[:-4] + ".fam", sep=r"\s+", header=None, dtype=str)[1].tolist()
    if have_bcftools:
        r = subprocess.run(["bcftools", "query", "-l", f], capture_output=True, text=True)
        return r.stdout.split() if r.returncode == 0 else None
    if f.endswith(".vcf.gz"):
        try:
            with gzip.open(f, "rt") as h:
                for line in h:
                    if line.startswith("#CHROM"):
                        return line.rstrip("\n").split("\t")[9:]
        except (OSError, EOFError):
            return None
    return None

def quick_check(pat):
    """Per-chromosome quick check. Returns (n_ok, problems list)."""
    files = [pat.replace("{C}", str(c)) for c in range(1, 23)] if "{C}" in pat else [pat]
    probs, ok = [], 0
    for f in files:
        tag = re.search(r"chr(\d+)", Path(f).name)
        tag = f"chr{tag.group(1)}" if tag and "{C}" in pat else Path(f).name
        p = Path(f)
        if not p.exists():
            probs.append(f"{tag}:missing"); continue
        if p.stat().st_size == 0:
            probs.append(f"{tag}:empty"); continue
        if f.endswith((".vcf.gz", ".bcf")):
            with open(f, "rb") as h:
                h.seek(-28, 2)
                if h.read() != BGZF_EOF:
                    probs.append(f"{tag}:no-EOF(truncated?)"); continue
            if not any(Path(f + e).exists() for e in (".tbi", ".csi")):
                probs.append(f"{tag}:no-index")   # usable, only a warning
            if have_bcftools and subprocess.run(["bcftools", "view", "-h", f], capture_output=True).returncode != 0:
                probs.append(f"{tag}:bad-header"); continue
        ok += 1
    noidx = [x for x in probs if x.endswith(":no-index")]
    if len(noidx) > 1:   # common and harmless for plink2: say it once
        probs = [x for x in probs if not x.endswith(":no-index")] + [f"no index on {len(noidx)} files (fine for plink2)"]
    return ok, len(files), probs

# ---------- 3./4. score every candidate ----------
rows = []
for pat, label in cands.items():
    probe = pat.replace("{C}", "22")
    if not Path(probe).exists():
        print(f"  skip (not on disk): {label}")
        continue
    s = samples_of(probe)
    if not s:
        print(f"  skip (cannot read samples): {probe}")
        continue
    S = set(s)
    counts = {pop: sum(pop_of.get(x) == pop for x in S) for pop in a.pops}
    if not any(counts.values()):
        continue
    ok, n, probs = quick_check(pat)
    for pop in a.pops:
        doc = pd.read_csv(out / "keep" / f"{pop}_documented.tsv", sep="\t", dtype=str)
        both = doc[doc.id1.isin(S) & doc.id2.isin(S)]
        vc = both.documented.value_counts()
        rows.append(dict(population=pop, dataset=label, pattern=pat, people=counts[pop], total_people=len(S),
                         PO=int(vc.get("PO", 0)), sibling=int(vc.get("sibling", 0)), second=int(vc.get("2nd", 0)),
                         third=int(vc.get("3rd", 0)), relative_pairs=len(both),
                         chrom_ok=f"{ok}/{n}", problems=";".join(probs) or "none",
                         usable=ok == n and not any(("missing" in x or "EOF" in x or "empty" in x or "bad-header" in x) for x in probs)))

if not rows:
    sys.exit("No dataset with these populations found. Widen --roots or --maxdepth.")
res = pd.DataFrame(rows).sort_values(["population", "usable", "relative_pairs", "people"], ascending=[True, False, False, False])
res.to_csv(out / "candidates.tsv", sep="\t", index=False)
pd.set_option("display.width", 200, "display.max_colwidth", 60)
for pop, g in res.groupby("population"):
    print(f"\n=== {pop} ===")
    print(g[["dataset", "people", "PO", "sibling", "second", "third", "chrom_ok", "usable", "problems"]].to_string(index=False))
    best = g[g.usable & (g.relative_pairs > 0)]
    if len(best):
        b = best.iloc[0]
        print(f"\nBest for {pop}: {b.dataset}\n  {b.pattern}\n  {b.relative_pairs} documented relative pairs among {b.people} people")
        print(f"  Next: bash ponderosa-improved/hive/positive_control/run.sh {pop}   (full corruption check, plink2 --keep, hap-IBD, PONDEROSA)")
    else:
        print(f"\nNo intact dataset with {pop} relatives yet. See problems above.")
print(f"\nFull table: {out}/candidates.tsv   keep files: {out}/keep/")
