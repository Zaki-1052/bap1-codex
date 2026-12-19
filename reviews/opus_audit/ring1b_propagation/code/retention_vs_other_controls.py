# research/reviews/opus_audit/ring1b_propagation/code/retention_vs_other_controls.py
"""Ring1Bctrl1 is the lowest control at the Bap1 core (flank-based 0.48 against the other three controls,
deletion_retention_overdispersed.tsv), so 'Ring1Bmut1 shows no deficit' within pair p1 may reflect ctrl1.
Recompute retention of mut1, mut2 and mut1+mut2 against the pooled controls ctrl2+ctrl3+ctrl4 (and all four),
with exact conditional (Fisher) intervals; flank reference and quiet-chromatin background reference.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import beta
from scipy.stats.contingency import odds_ratio

H = Path(__file__).resolve().parents[1]
d = pd.read_csv(H / "results/deletion_counts_dedup.tsv", sep="\t").set_index("library")
s = pd.read_csv("/data2/codex/research/investigations/ub_composition/other_assays/results/library_shares.tsv", sep="\t")
s = s[(s.assay == "RING1B_adult") & (s.route == "pairs")]
t = pd.read_csv("/data2/codex/research/investigations/ub_composition/other_assays/results/territory_shares.tsv",
                sep="\t", header=None, index_col=0)[1]
rows = []
refs = {"ctrl2+3+4": ["Ring1Bctrl2", "Ring1Bctrl3", "Ring1Bctrl4"],
        "all4ctrl": ["Ring1Bctrl1", "Ring1Bctrl2", "Ring1Bctrl3", "Ring1Bctrl4"]}
tests = {"mut1": ["Ring1Bmut1"], "mut2": ["Ring1Bmut2"], "mut1+mut2": ["Ring1Bmut1", "Ring1Bmut2"],
         "mut3": ["Ring1Bmut3"], "mut4": ["Ring1Bmut4"], "mut3+mut4": ["Ring1Bmut3", "Ring1Bmut4"],
         "ctrl1": ["Ring1Bctrl1"]}
for mode, cc, fc, dd in [("with_duplicates", "core_all", "flank_all", "with_duplicates"), ("dedup", "core_dedup", "flank_dedup", "unique")]:
    ss = s[s.dedup == dd].set_index("sample")
    bg = lambda libs: float(sum(ss.loc[x, "s_quiet"] / t["quiet"] * ss.loc[x, "readable_total"] for x in libs))
    for rname, rl in refs.items():
        for tname, tl in tests.items():
            if set(tl) & set(rl):
                continue
            mc, mf = int(d.loc[tl, cc].sum()), int(d.loc[tl, fc].sum())
            kc, kf = int(d.loc[rl, cc].sum()), int(d.loc[rl, fc].sum())
            r = odds_ratio([[mc, mf], [kc, kf]])
            lo, hi = r.confidence_interval(0.95)
            # background reference: core count share given background exposure
            n = mc + kc
            bm, br = bg(tl), bg(rl)
            plo = beta.ppf(.025, mc, n - mc + 1) if mc > 0 else 0.0
            phi = beta.ppf(.975, mc + 1, n - mc) if mc < n else 1.0
            conv = lambda q: (q / (1 - q)) * br / bm
            rows.append({"counts": mode, "reference": rname, "test": tname, "core": mc, "flank": mf, "ref_core": kc,
                         "ref_flank": kf, "flank_retention": r.statistic, "flank_lo": lo, "flank_hi": hi,
                         "bg_retention": (mc / bm) / (kc / br), "bg_lo": conv(plo), "bg_hi": conv(phi)})
R = pd.DataFrame(rows)
R.to_csv(H / "results/retention_vs_other_controls.tsv", sep="\t", index=False, float_format="%.4f")
pd.set_option("display.width", 220)
print(R.round(3).to_string(index=False))
