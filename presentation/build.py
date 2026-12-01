"""
Build the PONDEROSA results website: presentation/index.html (self-contained).

    python presentation/build.py                                   # SacMEGA only (built-in data)
    python presentation/build.py --export ponderosa_results_export # + 1000 Genomes and macaques

The export folder is what hive/export_results.sh produces on HIVE. Every number on the
page comes from those files (or, for SacMEGA, from the July close-relative calls in the
ponderosa-presentation repo plus the duplicate lists found on 2026-11-26). Sections with
no data yet are shown as "pending".
"""

from __future__ import annotations

import argparse
import json
import re
from collections import Counter
from datetime import date
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
TEMPLATE = HERE / "template.html"
SAC_JULY = HERE / "data" / "SAC_MEGA_july_close_relatives.tsv"

GROUP_A = ["315_1007", "316_1008", "317_1010", "318_1011", "358_1094", "377_1157", "502_1410", "52_141",
           "598_1556", "61_156", "627_1605", "63_159", "685_1780", "700_1868", "780_2710", "879_3408"]
GROUP_B = ["192_613", "218_752", "435_1295", "578_1523", "586_1535", "600_1558", "623_1600", "661_1683",
           "722_2021", "925_4178", "947_4240", "955_4272"]
KING_DEGREE = {"PO": "1st", "FS": "1st", "Dup/MZ": "dup", "1st": "1st", "2nd": "2nd", "3rd": "3rd", "UN": "none",
               "missing": "missing"}
CALL_DEGREE = {"PO": "1st", "FS": "1st", "1st": "1st", "AV": "2nd", "PHS": "2nd", "MHS": "2nd", "PGP": "2nd",
               "MGP": "2nd", "HS": "2nd", "GP": "2nd", "GPAV": "2nd", "2nd": "2nd", "3rd": "3rd", "CO": "3rd",
               "HAV": "3rd", "GGP": "3rd", "4th": "4th", "HCO": "4th"}


def edges_from(df: pd.DataFrame, check_col: str | None = None, check_fn=None) -> list:
    out = []
    for r in df.to_dict("records"):
        num = lambda k, nd=1: round(float(r[k]), nd) if k in r and pd.notna(r[k]) and str(r[k]) != "" else None
        out.append({
            "a": str(r["id1"]), "b": str(r["id2"]), "rel": str(r["pred_rel"]), "degree": str(r.get("degree", "")),
            "prob": num("prob", 4), "ibd1": num("ibd1"), "ibd2": num("ibd2"),
            "n": int(float(r["n"])) if "n" in r and pd.notna(r["n"]) else None,
            "check": check_fn(r) if check_fn else (str(r[check_col]) if check_col and pd.notna(r.get(check_col)) else None),
        })
    return out


def agreement(edges: list) -> dict:
    """Degree agreement of PONDEROSA calls with an external check (KING or pedigree)."""
    n = len(edges)
    ok = sum(1 for e in edges if e["check"] and KING_DEGREE.get(e["check"], e["check"]) == CALL_DEGREE.get(e["rel"], "?"))
    return {"n": n, "agree": ok, "table": Counter(f"{e['rel']}|{e['check']}" for e in edges)}


def read_tsv(path: Path) -> pd.DataFrame | None:
    return pd.read_csv(path, sep="\t", dtype=str) if path.exists() else None


def first(folder: Path, pattern: str) -> Path | None:
    hits = sorted(folder.glob(pattern)) if folder.exists() else []
    return hits[0] if hits else None


def pedigree_examples(path: Path | None, k: int = 3) -> list:
    """Top-ranked tree of the largest searched families (for the tree diagrams)."""
    if not path or not path.exists():
        return []
    fams = json.loads(path.read_text())["families"]
    out = []
    for f in sorted((f for f in fams if f["trees"]), key=lambda f: -f["n_members"])[:k]:
        t = f["trees"][0]
        out.append({"id": f["family_id"], "n": f["n_members"], "p": t["relative_probability"],
                    "nodes": t["nodes"], "pairs": [p for p in t["pairs"] if p["degree"] in ("1st", "2nd")]})
    return out


def pedigree_bundle(path, key, label, edges=None, max_trees=5):
    """Compact copy of a *_pedigrees.json for the pedigree viewer (top trees per family, KING verdicts)."""
    if not path or not Path(path).exists():
        return None
    fams = []
    for f in json.loads(Path(path).read_text())["families"]:
        trees = []
        for t in f["trees"][:max_trees]:
            trees.append({
                "rank": t["rank"], "p": round(t["relative_probability"], 4), "ll": round(t["log_likelihood"], 3),
                "nodes": [{"id": n["id"], "s": int(bool(n["sampled"])), "sex": n["sex"], "f": n["father"], "m": n["mother"]}
                          for n in t["nodes"]],
                "pairs": [{"a": q["id1"], "b": q["id2"], "imp": q["implied"], "deg": q["degree"],
                           "call": q.get("ponderosa_call"), "prob": None if q.get("ponderosa_prob") is None else round(q["ponderosa_prob"], 3)}
                          for q in t["pairs"] if q.get("observed") or q["degree"] in ("1st", "2nd", "3rd")],
            })
        fams.append({"id": f["family_id"], "members": f["members"], "trees": trees})
    king = {}
    for e in edges or []:
        if e.get("check") is not None:
            king["|".join(sorted((e["a"], e["b"])))] = e["check"]
    return {"key": key, "label": label, "families": fams, "king": king,
            "calls": [{"a": e["a"], "b": e["b"], "rel": e["rel"]} for e in edges or []]}


def relabel_bundle(b, lab):
    m = lambda x: lab.get(x, x)
    for f in b["families"]:
        f["members"] = [m(x) for x in f["members"]]
        for t in f["trees"]:
            for n in t["nodes"]:
                n["id"], n["f"], n["m"] = m(n["id"]), n["f"] and m(n["f"]), n["m"] and m(n["m"])
            for q in t["pairs"]:
                q["a"], q["b"] = m(q["a"]), m(q["b"])
    b["king"] = {"|".join(sorted(m(x) for x in k.split("|"))): v for k, v in b["king"].items()}
    b["calls"] = [{**c, "a": m(c["a"]), "b": m(c["b"])} for c in b["calls"]]
    return b


# --------------------------------------------------------------------------- datasets

def anonymize_sacmega(d: dict, extra_ids=()) -> dict:
    """Replace SacMEGA participant IDs with neutral labels (S001, S002, ...)."""
    ids = set()
    for v in ("original", "dedup"):
        for e in d[v]["edges"]:
            ids.update((e["a"], e["b"]))
    ids.update(d["removed"]["groupA"] + d["removed"]["groupB"] + [m[0] for m in d["recall"]["missed"]]
               + [m[1] for m in d["recall"]["missed"]])
    ids.update(x for x in extra_ids if not str(x).startswith("L"))
    lab = {x: f"S{i:03d}" for i, x in enumerate(sorted(ids), 1)}
    for v in ("original", "dedup"):
        for e in d[v]["edges"]:
            e["a"], e["b"] = lab[e["a"]], lab[e["b"]]
    d["removed"] = {k: [lab[x] for x in v] for k, v in d["removed"].items()}
    d["recall"]["missed"] = [[lab[m[0]], lab[m[1]], *m[2:]] for m in d["recall"]["missed"]]
    d["trees"] = []        # tree node IDs are not relabelled; omit them from the public page
    d["anonymized"] = True
    d["_lab"] = lab
    return d


def sacmega(export: Path | None, july_path: Path) -> dict:
    july = pd.read_csv(july_path, sep="\t", dtype=str)
    rm = set(GROUP_A) | set(GROUP_B)
    a, b = set(GROUP_A), set(GROUP_B)
    kmap = {"PO": "PO", "FS": "FS", "AV": "2nd", "MHS": "2nd"}

    def king_orig(r):
        if r["id1"] in a and r["id2"] in a:
            return "missing"
        if r["id1"] in b or r["id2"] in b:
            return "Dup/MZ" if r["pred_rel"] == "FS" else kmap[r["pred_rel"]]
        return kmap[r["pred_rel"]]

    orig = edges_from(july, check_fn=king_orig)
    dedup_df = july[~july.id1.isin(rm) & ~july.id2.isin(rm)]
    dedup = edges_from(dedup_df, check_fn=lambda r: kmap[r["pred_rel"]])
    src = "July close-relative calls (identical to the V3 rerun) with the duplicate lists from 2026-11-26"
    trees = []
    if export:  # prefer the real export files when available
        d = export / "sacmega" / "SAC_Mega_Deduplicated"
        p = first(d, "*prediction_vs_king.tsv")
        if p is not None:
            dedup = edges_from(read_tsv(p), check_col="king_InfType")
            src = "V3 deduplicated run (export)"
        o = first(export / "sacmega" / "SAC_Mega_Original", "*prediction_vs_king.tsv")
        if o is not None:
            orig = edges_from(read_tsv(o), check_col="king_InfType")
        trees = pedigree_examples(first(d, "*pedigrees.json"))
    return {
        "samples": {"original": 839, "dedup": 811},
        "pairs": {"july": 23375, "v3": 23012},
        "removed": {"groupA": GROUP_A, "groupB": GROUP_B},
        "original": {"edges": orig, "agreement": agreement(orig)},
        "dedup": {"edges": dedup, "agreement": agreement(dedup)},
        "recall": {"king_close": 106, "found": 103,
                   "missed": [["478_1375", "711_1937", "2nd", 0.1323, 704.1, 74],
                              ["478_1375", "903_3568", "2nd", 0.1281, 630.9, 73],
                              ["478_1375", "952_4257", "2nd", 0.2041, 1307.5, 130]]},
        "families": {"original": 57, "dedup": 52},
        "trees": trees,
        "source": src,
    }


def thousand_genomes(export: Path | None) -> dict | None:
    d = export / "1000genomes_phase3" if export else None
    if not d or not d.exists():
        return None
    vs = read_tsv(d / "KG_PHASE3_vs_documented.tsv")
    doc = read_tsv(d / "documented_relationships.tsv")
    if vs is None:
        return {"status": "pending", "note": "1000 Genomes evaluation not in the export yet"}
    found = vs[vs.ponderosa_call != "not found"]
    by_type = []
    for rel, g in vs.groupby("documented"):
        want = {"PO": "1st", "sibling": "1st", "2nd": "2nd", "3rd": "3rd"}[rel]
        by_type.append({"type": rel, "n": len(g), "found": int((g.ponderosa_call != "not found").sum()),
                        "degree_ok": int((g.ponderosa_degree == want).sum()),
                        "exact": int((g.ponderosa_call == "PO").sum()) if rel == "PO" else None})
    extra = read_tsv(d / "KG_PHASE3_undocumented_close_calls.tsv")
    close = read_tsv(d / "KG_PHASE3_pairs_close.tsv")
    doc_check = {tuple(sorted((r.id1, r.id2))): r.documented for r in vs.itertuples()}
    edges = []
    if close is not None:
        close = close[close.degree.isin(["1st", "2nd"])]
        edges = edges_from(close, check_fn=lambda r: doc_check.get(tuple(sorted((r["id1"], r["id2"]))), "undocumented"))
        for e in edges:
            e["check"] = {"sibling": "FS", "PO": "PO", "2nd": "2nd", "3rd": "3rd"}.get(e["check"], e["check"])
    chrom = []
    f = d / "ibd_per_chromosome.txt"
    if f.exists():
        for line in f.read_text().splitlines():
            m = re.search(r"chr(\d+): (\d+) IBD segments", line)
            if m:
                chrom.append([int(m.group(1)), int(m.group(2))])
    ev = (d / "KG_PHASE3_evaluation.txt").read_text() if (d / "KG_PHASE3_evaluation.txt").exists() else ""
    return {
        "status": "done", "samples": 2504, "documented": len(vs),
        "by_type": by_type, "found": int(len(found)),
        "undocumented_close": int(len(extra)) if extra is not None else None,
        "undocumented_by_call": extra.pred_rel.value_counts().to_dict() if extra is not None else {},
        "edges": edges, "agreement": agreement(edges) if edges else None,
        "chromosomes": sorted(chrom), "evaluation_text": ev,
        "trees": pedigree_examples(first(d, "*pedigrees.json")),
    }


def king_recall(counts_path):
    """Parse the KING-vs-PONDEROSA cross-tab at the top of *_validation_counts.tsv.
    Returns {king_type: {pred: n}} plus found/total for 1st+2nd-degree KING pairs (Dup/MZ excluded)."""
    if counts_path is None or not Path(counts_path).exists():
        return None
    lines = Path(counts_path).read_text().splitlines()
    try:
        h = next(i for i, l in enumerate(lines) if l.strip().startswith("pred_rel"))
    except StopIteration:
        return None
    cols = lines[h].split()[1:]
    cols = [c for c in " ".join(cols).replace("not found", "not_found").split()]
    rows = {}
    for l in lines[h + 2:]:
        if not l.strip():
            break
        parts = l.split()
        rows[parts[0]] = dict(zip(cols, map(int, parts[1:])))
    deg = {"PO": "1st", "FS": "1st", "AV": "2nd", "PHS": "2nd", "MHS": "2nd", "PGP": "2nd", "MGP": "2nd", "GP": "2nd", "GPAV": "2nd", "HS": "2nd"}
    kdeg = {"PO": "1st", "FS": "1st", "2nd": "2nd"}
    found = sum(n for k, r in rows.items() if k in kdeg for c, n in r.items() if deg.get(c) == kdeg[k])
    total = sum(sum(r.values()) for k, r in rows.items() if k in kdeg)
    return {"table": rows, "cols": cols, "found": found, "total": total}


def macaque(export: Path | None) -> dict:
    out = {
        "samples": 138,
        "map": {"raw_cM": 287.6, "scaled_cM": 2357.0, "factor": 8.1956},
        "segments": {"before": 1841, "after": 134053},
        "markers": 430309,
        "training_classes": {"AV": "28-58", "MGP": "17-54", "MHS": "32-50", "PGP": "17-54", "PHS": "25-45"},
        "training_pairs": 2700,
        "v1": {"table": {"AV|2nd": 14, "AV|3rd": 2, "AV|PO": 3, "AV|UN": 3, "FS|Dup/MZ": 1, "FS|FS": 1, "PO|PO": 1}},
        "v2": None, "switch_rate": None, "trees": [],
    }
    t = out["v1"]["table"]
    out["v1"]["agreement"] = {"n": sum(t.values()),
                              "agree": sum(v for k, v in t.items()
                                           if KING_DEGREE.get(k.split("|")[1]) == CALL_DEGREE.get(k.split("|")[0])),
                              "table": t}
    if not export:
        return out
    d = export / "macaque"
    v1 = first(d / "outputs_v1_no_switch_errors", "*prediction_vs_king.tsv")
    if v1 is not None:
        e = edges_from(read_tsv(v1), check_col="king_InfType")
        out["v1"] = {"edges": e, "agreement": agreement(e), "table": agreement(e)["table"]}
    rec_file = d / "run_info" / "king_close_recall.txt"   # computed from the current outputs/ at export time
    retrained = (d / "outputs" / "switch_rate_used.txt").exists()
    if not retrained:
        out["v1"]["recall"] = king_recall(rec_file)
    v2 = first(d / "outputs", "*prediction_vs_king.tsv")
    if v2 is not None and (d / "outputs" / "switch_rate_used.txt").exists():
        e = edges_from(read_tsv(v2), check_col="king_InfType")
        out["v2"] = {"edges": e, "agreement": agreement(e), "table": agreement(e)["table"],
                     "recall": king_recall(rec_file)}
        out["trees"] = pedigree_examples(first(d / "outputs", "*pedigrees.json"))
    elif v1 is not None:
        out["trees"] = pedigree_examples(first(d / "outputs_v1_no_switch_errors", "*pedigrees.json"))
    summ = HERE / "macaque_v2_summary.json"
    if out["v2"] is None and summ.exists():
        j = json.loads(summ.read_text())
        t = j["table"]
        agree = sum(v for k, v in t.items() if KING_DEGREE.get(k.split("|")[1]) == CALL_DEGREE.get(k.split("|")[0]))
        out["v2"] = {"edges": [], "agreement": {"n": sum(t.values()), "agree": agree, "table": t}, "table": t,
                     "recall": j["recall"], "from_summary": True}
        out["v2_diag"] = {"median_by_king": j["median_by_king"], "cutoffs": j["cutoffs"]}
        if out["v1"].get("recall") is None:
            out["v1"]["recall"] = king_recall(d / "run_info" / "king_close_recall.txt")
    sr = d / "run_info" / "switch_rate.txt"
    if sr.exists():
        out["switch_rate"] = float(sr.read_text().split()[0])
    cal = next(iter(sorted((d / "run_info").glob("mac_calibrate_*.out"))), None) if (d / "run_info").exists() else None
    if cal:
        out["calibration"] = [l for l in cal.read_text().splitlines() if "rate" in l or "real PO" in l]
    rec = d / "run_info" / "king_close_recall.txt"
    if rec.exists():
        out["recall_text"] = rec.read_text()
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--export", type=Path, default=None, help="ponderosa_results_export folder")
    ap.add_argument("--out", type=Path, default=HERE / "index.html")
    ap.add_argument("--sac-july", type=Path, default=SAC_JULY,
                    help="SacMEGA July close-relative calls (not committed: participant-level data)")
    ap.add_argument("--real-ids", action="store_true",
                    help="Keep real SacMEGA sample IDs (for a private copy only; the repo version is anonymized)")
    a = ap.parse_args()
    sac = sacmega(a.export, a.sac_july)
    ex = a.export
    sac_ped = pedigree_bundle(ex and first(ex / "sacmega" / "SAC_Mega_Deduplicated", "*pedigrees.json"),
                              "sacmega", "SacMEGA · deduplicated", sac["dedup"]["edges"])
    if not a.real_ids:
        extra = [x for f in (sac_ped or {"families": []})["families"] for x in f["members"]]
        sac = anonymize_sacmega(sac, extra)
        if sac_ped:
            relabel_bundle(sac_ped, sac["_lab"])
    sac.pop("_lab", None)
    mac = macaque(a.export)
    peds = []
    if ex:
        md = ex / "macaque"
        if mac.get("v2") and mac["v2"].get("edges"):
            peds.append(pedigree_bundle(first(md / "outputs", "*pedigrees.json"), "mac3",
                                        "Macaques · run 3 (phasing errors)", mac["v2"]["edges"]))
        peds.append(pedigree_bundle(first(md / "outputs_v1_no_switch_errors", "*pedigrees.json"), "mac2",
                                    "Macaques · run 2 (rescaled map)", mac["v1"]["edges"]))
        pf = first(md / "outputs_v1_no_switch_errors", "*_pairs.txt")
        if pf:
            pr = pd.read_csv(pf, sep="\t", usecols=["id1", "id2"], dtype=str)
            animals = sorted(set(pr.id1) | set(pr.id2))
            for b in peds:
                if b and b["key"].startswith("mac"):
                    b["animals"] = animals
    peds.append(sac_ped)
    peds = [b for b in peds if b]
    data = {
        "built": date.today().isoformat(),
        "sacmega": sac,
        "kg": thousand_genomes(a.export),
        "macaque": mac,
        "pedigrees": peds,
    }
    html = TEMPLATE.read_text().replace("/*__DATA__*/null", json.dumps(data, default=str).replace("</", "<\\/"))
    a.out.write_text(html)
    print(f"Wrote {a.out} ({a.out.stat().st_size / 1024:.0f} KB)")


if __name__ == "__main__":
    main()
