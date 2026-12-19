# research/investigations/ub_composition/code/crosstab.py
"""Cross-tabulate control-defined classes by DiffBind H2AK119ub overlay (up/down/invariant/none).

For each adult H2AK119ub library: fragment counts in each (class, overlay) cell. Reports
(1) where DiffBind-down and -up fragments sit among the control classes, and
(2) date-paired log2 mutant/control share for each class after removing DiffBind up/down
    peaks, i.e. what the rest of each class does.
"""
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from pathlib import Path

LAB = "/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"
FRAG = Path("/data2/codex/work/retained/fragments")
META = "/data2/codex/research/investigations/fragments/results/public_metadata.tsv"
CLASSES = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only", "unreadable"]
OVL = ["none", "up", "down", "invariant"]
CHROMS = [f"chr{i}" for i in range(1, 20)]
BIN = 50

z = np.load(LAB)
lab = {c: z[f"lab_{c}"] for c in CHROMS}
ovl = {c: z[f"ovl_{c}"] for c in CHROMS}
terr = np.zeros((8, 4), dtype=np.int64)
for c in CHROMS:
    terr += np.bincount(lab[c].astype(np.int64) * 4 + ovl[c], minlength=32).reshape(8, 4)

meta = pd.read_csv(META, sep="\t", dtype=str)
meta = meta[meta.public_name.str.startswith("H2AK119ubLate")]
rows = []
for _, r in meta.iterrows():
    t = pq.read_table(FRAG / f"{r.run_accession}.parquet", columns=["ch", "left", "span", "mapq"]).to_pandas()
    t = t[t.mapq >= 30].drop_duplicates(["ch", "left", "span"])
    m = np.zeros((8, 4), dtype=np.int64)
    for ch, sub in t.groupby("ch"):
        c = f"chr{int(ch)}"
        b = np.minimum((sub.left.to_numpy(np.int64) + sub.span.to_numpy(np.int64) // 2) // BIN, lab[c].size - 1)
        m += np.bincount(lab[c][b].astype(np.int64) * 4 + ovl[c][b], minlength=32).reshape(8, 4)
    for i, cl in enumerate(CLASSES):
        for j, o in enumerate(OVL):
            rows.append({"public_name": r.public_name, "date": r.collection_date,
                         "genotype": "mut" if "Mut" in r.public_name else "ctrl",
                         "cls": cl, "ovl": o, "n": int(m[i, j])})
df = pd.DataFrame(rows)
df.to_csv("results/crosstab_counts.tsv", sep="\t", index=False)
tdf = pd.DataFrame(terr, index=CLASSES, columns=OVL)
tdf.to_csv("results/crosstab_territory_bins.tsv", sep="\t")

rd = df[df.cls != "unreadable"]
tot = rd.groupby("public_name").n.sum()
rd = rd.assign(share=rd.n / rd.public_name.map(tot))
pooled = rd.groupby(["genotype", "cls", "ovl"]).n.sum().unstack("ovl")
print("territory (Mb) by class x overlay:\n", (tdf * BIN / 1e6).round(2))
for g in ["ctrl", "mut"]:
    p = pooled.loc[g]
    print(f"\n{g}: share of all readable fragments by class x overlay (%)")
    print((100 * p / p.values.sum()).round(2))
for o in ["down", "up"]:
    p = pooled.xs(o, axis=1)
    print(f"\nwhere DiffBind-{o} fragments sit (% of that overlay, pooled):")
    print((100 * p.unstack("genotype") / p.unstack("genotype").sum()).round(1))

# date-paired log2 share ratio per class, excluding up/down overlays, and for each overlay
out = []
for d, sub in rd.groupby("date"):
    for key, mask in [("class_excl_updown", sub.ovl.isin(["none", "invariant"])), ("class_all", sub.ovl.notna())]:
        s = sub[mask].groupby(["public_name", "genotype", "cls"]).share.sum().reset_index()
        for cl, ss in s.groupby("cls"):
            lm = np.log2(ss[ss.genotype == "mut"].share).mean()
            lc = np.log2(ss[ss.genotype == "ctrl"].share).mean()
            out.append({"date": d, "set": key, "cls": cl, "log2_mut_ctrl": lm - lc})
e = pd.DataFrame(out)
e.to_csv("results/crosstab_date_effects.tsv", sep="\t", index=False)
w = e.pivot_table(index=["set", "cls"], columns="date", values="log2_mut_ctrl")
w["mean"] = w.mean(axis=1)
print("\nlog2 mut/ctrl share by date:\n", w.round(3))
