"""
1000 Genomes phase 3, step 3: compare PONDEROSA to the documented relationships.

    python ponderosa-improved/hive/1kg_phase3/03_evaluate.py KG_PHASE3
"""
import sys
from pathlib import Path
import pandas as pd

d = Path(sys.argv[1] if len(sys.argv) > 1 else "KG_PHASE3")
tr = pd.read_csv(d / "documented_relationships.tsv", sep="\t", dtype=str)
p = pd.read_csv(d / "outputs" / f"{d.name}_pairs.txt", sep="\t", dtype=str)
key = lambda a, b: tuple(sorted((a, b)))
calls = {key(a, b): (g, c) for a, b, g, c in zip(p.id1, p.id2, p.degree, p.pred_rel)}
tr["ponderosa_degree"] = [calls.get(key(a, b), ("not found", "not found"))[0] for a, b in zip(tr.id1, tr.id2)]
tr["ponderosa_call"] = [calls.get(key(a, b), ("not found", "not found"))[1] for a, b in zip(tr.id1, tr.id2)]
want = {"PO": "1st", "sibling": "1st", "2nd": "2nd", "3rd": "3rd"}
tr["degree_ok"] = [want[t] == g for t, g in zip(tr.documented, tr.ponderosa_degree)]
tr.to_csv(d / "outputs" / f"{d.name}_vs_documented.tsv", sep="\t", index=False)

print(f"Documented relationships: {len(tr)}")
for rel, g in tr.groupby("documented"):
    found = (g.ponderosa_call != "not found").mean()
    print(f"  {rel:8s} n={len(g):3d}  found {found:6.1%}  correct degree {g.degree_ok.mean():6.1%}")
po = tr[tr.documented == "PO"]
if len(po):
    print(f"  PO called exactly PO: {(po.ponderosa_call == 'PO').mean():.1%}")
print("\nDocumented (rows) vs PONDEROSA call (columns):")
print(pd.crosstab(tr.documented, tr.ponderosa_call).to_string() if len(tr)
      else "  (no documented relationships between two sequenced people)")

close = p[p.degree.isin(["1st", "2nd"])]
doc = {key(a, b) for a, b in zip(tr.id1, tr.id2)}
# a plain list index on an empty frame selects columns, not rows, so force a boolean Series
mask = pd.Series([key(a, b) not in doc for a, b in zip(close.id1, close.id2)],
                 index=close.index, dtype=bool)
extra = close[mask]
print(f"\nPONDEROSA 1st/2nd-degree calls not documented: {len(extra)}")
if len(extra):
    print(extra.pred_rel.value_counts().to_string())
extra.to_csv(d / "outputs" / f"{d.name}_undocumented_close_calls.tsv", sep="\t", index=False)
