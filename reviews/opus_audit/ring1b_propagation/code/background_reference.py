# research/reviews/opus_audit/ring1b_propagation/code/background_reference.py
"""Is the Bap1 flank a neutral reference for the floxed-core test in RING1B libraries?

The settle_ctrl3 test compares core fragments with fragments in 10 kb of Bap1 flank. In RING1B libraries the
core sits at background (quiet-chromatin) density while the flanks carry some RING1B signal (enrichment 1-2x
genome; logs/core_enrichment.log), and RING1B redistributes in mutants. Alternative reference: each library's
quiet-chromatin background density (other_assays class 'quiet': no control peak of any mark within 5 kb).
retention_bg = [core_m / (e_quiet_m * N_m)] / [core_c / (e_quiet_c * N_c)], N = readable fragments of the same
dedup mode, so the genome-size constant cancels within a pair. Exact Poisson-ratio (binomial) interval on the
core counts, treating the background denominators as fixed (they are millions of fragments).
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import beta

H = Path(__file__).resolve().parents[1]
d = pd.read_csv(H / "results/deletion_counts_dedup.tsv", sep="\t").set_index("library")
s = pd.read_csv("/data2/codex/research/investigations/ub_composition/other_assays/results/library_shares.tsv", sep="\t")
s = s[(s.assay == "RING1B_adult") & (s.route == "pairs")]
t = pd.read_csv("/data2/codex/research/investigations/ub_composition/other_assays/results/territory_shares.tsv",
                sep="\t", header=None, index_col=0)[1]
rows = []
for mode, core_col, dedup in [("with_duplicates", "core_all", "with_duplicates"), ("dedup", "core_dedup", "unique")]:
    ss = s[s.dedup == dedup].set_index("sample")
    for p, (c, m) in {"p1": ("Ring1Bctrl1", "Ring1Bmut1"), "p2": ("Ring1Bctrl2", "Ring1Bmut2"),
                      "p3": ("Ring1Bctrl3", "Ring1Bmut3"), "p4": ("Ring1Bctrl4", "Ring1Bmut4")}.items():
        bg = {x: ss.loc[x, "s_quiet"] / t["quiet"] * ss.loc[x, "readable_total"] for x in (c, m)}  # e_quiet * N
        kc, km = int(d.loc[c, core_col]), int(d.loc[m, core_col])
        # km | (km+kc) ~ Binomial(n, pi), pi = r*bg_m / (r*bg_m + bg_c); invert to an interval for r
        n = kc + km
        lo = beta.ppf(.025, km, n - km + 1) if km > 0 else 0.0
        hi = beta.ppf(.975, km + 1, n - km) if km < n else 1.0
        conv = lambda q: (q / (1 - q)) * bg[c] / bg[m]
        rows.append({"counts": mode, "pair": p, "core_ctrl": kc, "core_mut": km,
                     "flank_based_retention": (d.loc[m, core_col] / d.loc[m, core_col.replace("core", "flank")]) /
                                              (d.loc[c, core_col] / d.loc[c, core_col.replace("core", "flank")]),
                     "background_based_retention": (km / bg[m]) / (kc / bg[c]), "bg_lo": conv(lo), "bg_hi": conv(hi),
                     "flank_density_ratio_mut_over_ctrl": (d.loc[m, core_col.replace("core", "flank")] / bg[m]) /
                                                          (d.loc[c, core_col.replace("core", "flank")] / bg[c])})
R = pd.DataFrame(rows)
R.to_csv(H / "results/deletion_background_reference.tsv", sep="\t", index=False, float_format="%.4f")
pd.set_option("display.width", 220)
print(R.round(3).to_string(index=False))
