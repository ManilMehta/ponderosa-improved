"""
Which populations in CAAPA freeze 3 contain close relatives? Reads the KING table from
07_king_all.sbatch and the labels from 00_populations.py; writes f3_work/pops/relatives_by_population.tsv.
"""
import argparse
from pathlib import Path
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--king", default="f3_work/king_all/king.kin0")
ap.add_argument("--pops", default="f3_work/pops/sample_populations.tsv")
a = ap.parse_args()

k = pd.read_csv(a.king, sep="\t")
k.columns = [c.lstrip("#") for c in k.columns]
pops = pd.read_csv(a.pops, sep="\t", dtype=str).set_index("iid")
key = pops.study + "_" + pops.population
k["p1"], k["p2"] = k.IID1.map(key), k.IID2.map(key)

def degree(x):
    return "Dup/MZ" if x > 0.354 else "1st" if x > 0.177 else "2nd" if x > 0.0884 else "3rd"
k["degree"] = k.KINSHIP.map(degree)

same = k[k.p1 == k.p2].copy()
n = pops.groupby(key).size()
t = same.pivot_table(index="p1", columns="degree", values="KINSHIP", aggfunc="count").fillna(0).astype(int)
for c in ["Dup/MZ", "1st", "2nd", "3rd"]:
    if c not in t:
        t[c] = 0
t = t[["Dup/MZ", "1st", "2nd", "3rd"]]
t.insert(0, "people", n.reindex(t.index).fillna(0).astype(int))
t["close(1st+2nd)"] = t["1st"] + t["2nd"]
t = t.sort_values(["close(1st+2nd)", "3rd"], ascending=False)
t.index.name = "population"
t.to_csv("f3_work/pops/relatives_by_population.tsv", sep="\t")

print("Close relatives within each population (KING kinship thresholds)\n")
print(t[t["close(1st+2nd)"] > 0].to_string())
print("\n-- populations with 3rd-degree pairs only --")
print(t[(t["close(1st+2nd)"] == 0) & (t["3rd"] > 0)].head(15).to_string())
cross = k[(k.p1 != k.p2) & (k.degree.isin(["1st", "2nd", "Dup/MZ"]))]
print(f"\ncross-population close pairs: {len(cross)}")
if len(cross):
    print(cross[["IID1", "IID2", "p1", "p2", "KINSHIP", "degree"]].head(20).to_string(index=False))
print("\nBest positive control = most 1st/2nd-degree pairs with enough people to run.")
