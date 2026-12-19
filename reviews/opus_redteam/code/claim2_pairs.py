# research/reviews/opus_redteam/code/claim2_pairs.py
"""Library-pair check of digestion: for every same-date mutant/control H2AK119ub library pair, the share gain
at all control H3K27ac elements (body, ratio of sums) and the top-minus-bottom ac-density-decile difference,
overall and within mononucleosomal fragments, against the pair's difference in subnucleosomal fraction."""
import itertools, numpy as np, pandas as pd
from pathlib import Path
from scipy.stats import pearsonr
S = Path("/data2/codex/work/scratch/opus/redteam"); OUT = Path("/data2/codex/research/reviews/opus_redteam/results")
fl = pd.read_csv(OUT / "claim2_fragment_length_by_library.tsv", sep="\t", index_col=0)
fl = fl[fl.mark == "H2AK119ubLate"]
el = pd.read_csv(OUT / "claim2_elements.tsv.gz", sep="\t", index_col=0)
q = pd.qcut(el.ac_density, 10, labels=False)
E = {s: pd.read_csv(S / f"counts/elem_{s}.tsv.gz", sep="\t").set_index("id").loc[el.index] for s in fl.index}
T = {s: pd.read_csv(S / f"counts/tot_{s}.tsv", sep="\t").iloc[0] for s in fl.index}
rows = []
for d, g in fl.groupby("date"):
    for mu, ct in itertools.product(g[g.genotype == "mut"].index, g[g.genotype == "ctrl"].index):
        r = {"date": d, "mut": fl.loc[mu, "public_name"], "ctrl": fl.loc[ct, "public_name"], "d_sub": fl.loc[mu, "sub"] - fl.loc[ct, "sub"]}
        for cls, cols, tc in [("all", ["body_sub", "body_mono", "body_di"], "readable_total"), ("mono", ["body_mono"], "readable_mono")]:
            nm = E[mu][cols].sum(axis=1) / T[mu][tc]; nc = E[ct][cols].sum(axis=1) / T[ct][tc]
            r[f"all_elements_{cls}"] = np.log2(nm.sum() / nc.sum())
            r[f"top_minus_bottom_{cls}"] = np.log2(nm[q == 9].sum() / nc[q == 9].sum()) - np.log2(nm[q == 0].sum() / nc[q == 0].sum())
        rows.append(r)
P = pd.DataFrame(rows)
pd.set_option("display.width", 200)
print(P.round(3).to_string(index=False))
for c in ["all_elements_all", "top_minus_bottom_all", "all_elements_mono", "top_minus_bottom_mono"]:
    b = np.polyfit(P.d_sub, P[c], 1)
    print(f"{c}: r with d_sub {pearsonr(P.d_sub, P[c])[0]:+.2f} (pairs share libraries; descriptive), fitted value at d_sub=0 {b[1]:+.3f}, slope {b[0]:+.2f}")
P.to_csv(OUT / "claim2_library_pairs.tsv", sep="\t", index=False)
