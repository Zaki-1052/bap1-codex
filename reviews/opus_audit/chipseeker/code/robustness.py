# reviews/opus_audit/chipseeker/code/robustness.py
"""For every class contrast (coarse categories), compare the lab specification (generation B, lab summit window,
+-1 kb promoter, chr1-19,X) with each alternative: other geometry, +-3 kb, autosomes only. Count contrasts whose
interval excludes zero in the lab specification and that change sign or lose resolution under the alternative."""
from pathlib import Path
import pandas as pd

R = Path(__file__).resolve().parents[1] / "results"
c = pd.read_csv(R / "contrasts.tsv.gz", sep="\t")
c = c[(c.gen == "B") & (c.bins == "coarse")]
stats = ["down_minus_inv", "up_minus_inv", "down_minus_up"]
key = ["label", "category"]
ref = c[(c.geometry == "lab_summit") & (c.tss == 1000) & (c.chromset == "chr1-19,X")].set_index(key)
rows = []
for (geo, tss, cs), g in c.groupby(["geometry", "tss", "chromset"]):
    if (geo, tss, cs) == ("lab_summit", 1000, "chr1-19,X"):
        continue
    g = g.set_index(key)
    for s in stats:
        a, b = ref[[s, s + "_lo", s + "_hi"]], g[[s, s + "_lo", s + "_hi"]].reindex(a.index) if False else g[[s, s + "_lo", s + "_hi"]]
        j = ref[[s, s + "_lo", s + "_hi"]].join(b, rsuffix="_alt", how="inner").dropna()
        res = (j[s + "_lo"] > 0) | (j[s + "_hi"] < 0)
        alt_res = (j[s + "_lo_alt"] > 0) | (j[s + "_hi_alt"] < 0)
        flip = res & alt_res & (j[s] * j[s + "_alt"] < 0)
        lost = res & ~alt_res
        for idx in j.index[flip | lost]:
            rows.append(dict(alt_geometry=geo, alt_tss=tss, alt_chromset=cs, stat=s, label=idx[0], category=idx[1],
                             lab=round(j.loc[idx, s] * 100, 1), lab_ci=f"[{j.loc[idx, s+'_lo']*100:.1f},{j.loc[idx, s+'_hi']*100:.1f}]",
                             alt=round(j.loc[idx, s + "_alt"] * 100, 1),
                             alt_ci=f"[{j.loc[idx, s+'_lo_alt']*100:.1f},{j.loc[idx, s+'_hi_alt']*100:.1f}]",
                             change="sign flip" if flip.loc[idx] else "interval now includes 0"))
o = pd.DataFrame(rows)
o.to_csv(R / "robustness_changes.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(o.to_string(index=False))
print("contrasts resolved in lab spec:", int(((ref[[s + '_lo' for s in stats]].values > 0) | (ref[[s + '_hi' for s in stats]].values < 0)).sum()),
      "of", ref[stats].notna().values.sum())
