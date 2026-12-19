# research/reviews/opus_audit/genotype_sweep_chromatin/swap_retention.py
"""Bap1 retention of the two early H2A.Z-family libraries whose genome-wide profile matches the
other antibody (identity_corr.py), measured against the controls of the apparent mark."""
from pathlib import Path
import pandas as pd
from scipy.stats.contingency import odds_ratio
OUT = Path(__file__).resolve().parent
d = pd.read_csv(OUT / "genotype_chromatin_full.tsv", sep="\t").set_index("library")
rows = []
for lib, apparent in [("H2AZac_early_mut3", "H2AZub"), ("H2AZub_early_mut2", "H2AZac")]:
    ctrl = [f"{apparent}_early_ctrl{i}" for i in range(1, 5)]
    for fl, cols in [("A", ["Ldist", "prom", "R"]), ("B", ["Ldist", "R"])]:
        k, n = d.loc[lib, "core"], sum(d.loc[lib, c] for c in cols)
        K, N = d.loc[ctrl, "core"].sum(), sum(d.loc[ctrl, c].sum() for c in cols)
        r = odds_ratio([[int(k), int(n)], [int(K), int(N)]])
        lo, hi = r.confidence_interval(0.95)
        rows.append({"library": lib, "apparent_mark": apparent, "flank": fl, "core": k, "flank_n": n,
                     "ref_core": K, "ref_flank": N, "retention": (k / n) / (K / N), "lo": lo, "hi": hi})
df = pd.DataFrame(rows)
df.to_csv(OUT / "swap_retention.tsv", sep="\t", index=False, float_format="%.4g")
print(df.to_string(index=False, float_format=lambda x: f"{x:.3g}"))
