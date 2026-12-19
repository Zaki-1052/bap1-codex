# research/reviews/opus_audit/gst_scale/code/spread_and_frip.py
"""(a) Within-genotype, within-batch SD of per-library log2(size factor / DiffBind full-library size) for each
scale, to compare measured genotype offsets with replicate noise. (b) FRiP (share of MAPQ>=30 unique autosomal
fragments in the 199,515 adult windows) by age and genotype, relevant to cross-age DiffBind comparisons
(section 77 aging files: adult 8 vs young 7 per genotype). Outputs: results/scale_spread.tsv, results/frip_age.tsv"""
from pathlib import Path
import numpy as np, pandas as pd
RES = Path(__file__).resolve().parents[1] / "results"
sf = pd.read_csv(RES / "size_factors.tsv", sep="\t", dtype={"batch": str})
rows = []
for col in [c for c in sf.columns if c.startswith("sf_") and c != "sf_diffbind_full"]:
    x = np.log2(sf[col] / sf.sf_diffbind_full)
    for (stage, batch, g), s in sf.assign(x=x).groupby(["stage", "batch", "genotype"]):
        if len(s) > 1:
            rows.append(dict(scale=col, stage=stage, batch=batch, genotype=g, n=len(s), sd=s.x.std(ddof=1), range=s.x.max() - s.x.min()))
S = pd.DataFrame(rows); S.to_csv(RES / "scale_spread.tsv", sep="\t", index=False)
print(S.round(3).to_string())
L = pd.read_csv(RES / "heldout_libraries.tsv", sep="\t", dtype={"batch": str})
L["age"] = np.where(L.stage == "adult", "adult", "young")
F = L.groupby(["age", "genotype"]).FRiP.agg(["mean", "count", "min", "max"]).reset_index()
F["frip_share"] = 2 ** F["mean"]
F.to_csv(RES / "frip_age.tsv", sep="\t", index=False)
print(F.round(3).to_string())
a = F.set_index(["age", "genotype"])["mean"]
print("adult-minus-young log2 FRiP: ctrl %.3f mut %.3f; difference mut-ctrl %.3f" % (
    a["adult", "ctrl"] - a["young", "ctrl"], a["adult", "mut"] - a["young", "mut"],
    (a["adult", "mut"] - a["young", "mut"]) - (a["adult", "ctrl"] - a["young", "ctrl"])))
