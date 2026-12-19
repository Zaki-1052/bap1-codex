# research/reviews/opus_audit/genotype_sweep_chromatin/ring1b_pooled.py
"""RING1B: pooled tests of the two mutant libraries without apparent deletion (260810 i2, i4)
and the two with apparent deletion (i6, 260430 i10) against pooled controls (i1, i3, i5, i9),
and Mantel-Haenszel over the within-run pairs, using position-collapsed fragments (primary),
raw read-1 fragments and samtools-style reads (settle_ctrl3 convention)."""
import time
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats.contingency import odds_ratio
from statsmodels.stats.contingency_tables import StratifiedTable
OUT = Path(__file__).resolve().parent
b = pd.read_csv(OUT / "bam_counts.tsv", sep="\t").set_index("library")
C = ["RING1B_260810_i1_ctrl", "RING1B_260810_i3_ctrl", "RING1B_260810_i5_ctrl", "RING1B_260430_i9_ctrl"]
SETS = {"i2+i4 (no apparent deletion)": ["RING1B_260810_i2_mut", "RING1B_260810_i4_mut"],
        "i6+i10 (apparent deletion)": ["RING1B_260810_i6_mut", "RING1B_260430_i10_mut"]}
PAIRS = {"i2+i4 (no apparent deletion)": [("RING1B_260810_i2_mut", "RING1B_260810_i1_ctrl"), ("RING1B_260810_i4_mut", "RING1B_260810_i3_ctrl")],
         "i6+i10 (apparent deletion)": [("RING1B_260810_i6_mut", "RING1B_260810_i5_ctrl"), ("RING1B_260430_i10_mut", "RING1B_260430_i9_ctrl")]}
rows = []
for conv, pre in [("fragments_collapsed", "col_"), ("fragments_raw", "frag_"), ("reads_both_mates_with_dups", "read_")]:
    for fl, cols in [("A", ["Ldist", "prom", "R"]), ("B", ["Ldist", "R"])]:
        core = lambda L: int(b.loc[L, pre + "core"].sum()) if isinstance(L, list) else int(b.loc[L, pre + "core"])
        fla = lambda L: int(sum(b.loc[L, pre + x].sum() for x in cols)) if isinstance(L, list) else int(sum(b.loc[L, pre + x] for x in cols))
        for name, M in SETS.items():
            r = odds_ratio([[core(M), fla(M)], [core(C), fla(C)]])
            lo, hi = r.confidence_interval(0.95)
            st = StratifiedTable([np.array([[core(m), fla(m)], [core(c), fla(c)]], float) for m, c in PAIRS[name]])
            mlo, mhi = st.oddsratio_pooled_confint()
            rows.append({"convention": conv, "flank": fl, "set": name, "mut_core": core(M), "mut_flank": fla(M),
                         "ctrl_core": core(C), "ctrl_flank": fla(C), "pooled_or": r.statistic, "lo": lo, "hi": hi,
                         "mh_pairs_or": st.oddsratio_pooled, "mh_lo": mlo, "mh_hi": mhi})
df = pd.DataFrame(rows)
df.to_csv(OUT / "ring1b_pooled.tsv", sep="\t", index=False, float_format="%.4g")
print(time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime()))
print(df.to_string(index=False, float_format=lambda x: f"{x:.3g}"))

# Direct contrast added at 20:1x UTC: i2+i4 against i6+i10 (both mutant-labelled), all conventions.
rows2 = []
for conv, pre in [("fragments_collapsed", "col_"), ("fragments_raw", "frag_"), ("reads_both_mates_with_dups", "read_")]:
    for fl, cols in [("A", ["Ldist", "prom", "R"]), ("B", ["Ldist", "R"])]:
        A = SETS["i2+i4 (no apparent deletion)"]; B = SETS["i6+i10 (apparent deletion)"]
        a_c = int(b.loc[A, pre + "core"].sum()); a_f = int(sum(b.loc[A, pre + x].sum() for x in cols))
        b_c = int(b.loc[B, pre + "core"].sum()); b_f = int(sum(b.loc[B, pre + x].sum() for x in cols))
        r = odds_ratio([[a_c, a_f], [b_c, b_f]])
        lo, hi = r.confidence_interval(0.95)
        rows2.append({"convention": conv, "flank": fl, "i2i4_core": a_c, "i2i4_flank": a_f, "i6i10_core": b_c,
                      "i6i10_flank": b_f, "or_i2i4_vs_i6i10": (a_c / a_f) / (b_c / b_f), "lo": lo, "hi": hi})
d2 = pd.DataFrame(rows2)
d2.to_csv(OUT / "ring1b_direct_contrast.tsv", sep="\t", index=False, float_format="%.4g")
print(d2.to_string(index=False, float_format=lambda x: f"{x:.3g}"))
