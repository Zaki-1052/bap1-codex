# reviews/opus_audit/chipseeker/code/tv.py
"""Total-variation distance between class annotation distributions (coarse 4 categories), with a
leave-one-chromosome-out jackknife. Used for 3C 'downregulated regions became similarly distributed to invariant'.
TV = 0.5 * sum_c |share_a(c) - share_b(c)|; 0 = identical distributions."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
from stats import load, jack, CHROMS

R = Path(__file__).resolve().parents[1] / "results"
r, m = load()
m = m[m.chr.isin(CHROMS) & m.tss.eq(1000) & m.geometry.isin(["lab_summit", "fullpeak", "window401"])]
cats = ["Promoter", "Exon/UTR", "Intron", "Downstream/Intergenic"]
out = []
for (gen, lab, geo), g in m.groupby(["gen", "label", "geometry"]):
    tab = {ch: np.array([[((h.cls == cl) & (h.coarse == c)).sum() for c in cats] for cl in ["up", "down", "invariant"]], float)
           for ch, h in g.groupby("chr")}
    for a, b, (i, j) in [("down", "invariant", (1, 2)), ("up", "invariant", (0, 2)), ("down", "up", (1, 0))]:
        if sum(t[i].sum() for t in tab.values()) == 0:
            continue
        est, se, lo, hi = jack(tab, lambda t: 0.5 * np.abs(t[i] / t[i].sum() - t[j] / t[j].sum()).sum())
        out.append(dict(gen=gen, label=lab, geometry=geo, a=a, b=b, TV=est, lo=lo, hi=hi))
o = pd.DataFrame(out)
o.to_csv(R / "tv_distance.tsv", sep="\t", index=False)
print(o[o.label.str.contains("K27me3")].round(3).to_string(index=False))
