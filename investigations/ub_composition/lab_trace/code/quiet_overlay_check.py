# research/investigations/ub_composition/lab_trace/code/quiet_overlay_check.py
"""Do the quiet windows that gain overlap mutant DiffBind ub-up peaks (which control-only labels
cannot exclude)? Fraction of quiet windows touching ub-up / ub-down / ub-invariant full peaks, and
the A-density decile comparison (depth_q30u, ratio of sums) after dropping windows touching any
DiffBind-tested H2AK119ub peak."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

LIBS = [f"Ctrl{i}" for i in range(1, 7)] + [f"Mut{i}" for i in range(1, 7)]
res = Path(sys.argv[1])
_z = np.load("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz")
ovl = {f"chr{i}": _z[f"ovl_chr{i}"] for i in range(1, 20)}  # load once; npz access decompresses each time
rows = []
for sc in ["depth_q30u", "rnorm"]:
    parts = []
    for s in ["me3late", "quietwin"]:
        d = pd.read_csv(res / f"region_matrix_{s}_{sc}.tsv.gz", sep="\t")
        tag = []
        for r in d.itertuples():
            o = ovl[r.chrom][r.start // 50:(r.end - 1) // 50 + 1]
            tag.append((int((o == 1).any()), int((o == 2).any()), int((o == 3).any())))
        t = np.array(tag)
        nb = np.ceil(d.end / 50) - np.floor(d.start / 50)
        c, m = d[LIBS[:6]].mean(axis=1), d[LIBS[6:]].mean(axis=1)
        ok = (c > 0) & (m > 0)
        p = pd.DataFrame({"set": "quiet" if s == "quietwin" else "me3", "c": c, "m": m, "dens": (c + m) / 2 / nb,
                          "up": t[:, 0], "down": t[:, 1], "inv": t[:, 2]})[ok]
        print(sc, s, "n", len(p), "touch ub_up", round(p.up.mean(), 3), "ub_down", round(p.down.mean(), 3), "ub_invariant", round(p.inv.mean(), 3))
        parts.append(p)
    p = pd.concat(parts, ignore_index=True)
    p["dec"] = pd.qcut(p.dens, 10, labels=False) + 1
    clean = p[(p.up == 0) & (p.down == 0) & (p.inv == 0)]
    for i in range(1, 11):
        r = {"scale": sc, "A_density_decile": i}
        for lab, q in [("all", p), ("no_ub_peak", clean)]:
            for k in ["me3", "quiet"]:
                g = q[(q.dec == i) & (q.set == k)]
                r[f"n_{k}_{lab}"] = len(g)
                r[f"ros_{k}_{lab}"] = np.log2(g.m.sum() / g.c.sum()) if len(g) else np.nan
        rows.append(r)
out = pd.DataFrame(rows)
out.to_csv(res / "quiet_overlay_check.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(out.round(3).to_string(index=False))
