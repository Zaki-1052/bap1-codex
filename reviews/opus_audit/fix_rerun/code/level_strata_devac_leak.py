# research/reviews/opus_audit/fix_rerun/code/level_strata_devac_leak.py
"""Size of the remaining overlap in level_strata.py (not changed there): under the held-out H3K27ac stratifier
the dev_ac column (control developmental change, element_effects.tsv.gz) still uses all adult control H3K27ac
libraries, including the controls of the level date. Recompute dev_ac by decile with the adult controls of the
other H3K27ac dates only, and compare. Reads the rerun temporal_order results. Output: OUT.tsv
Usage: python level_strata_devac_leak.py OUT.tsv
"""
import sys

import numpy as np
import pandas as pd

R = "/data2/codex/research/investigations/temporal_order/results/"
C = pd.read_csv(R + "peak_counts.tsv.gz", sep="\t", index_col=0)
L = pd.read_csv(R + "libraries.tsv", sep="\t", dtype={"date": str})
E = pd.read_csv(R + "element_effects.tsv.gz", sep="\t", index_col=0)
E = E[E.base_ok]
cpm = (C.loc[E.index] + 0.5) / L.set_index("name").readable_total * 1e6
ac = L[(L.mark == "ac") & (L.age == "adult")]
p12c = L[(L.mark == "ac") & (L.age == "P12") & (L.genotype == "ctrl")].name
rows = []
for dsel in sorted(ac.date.unique()):
    lvl = np.log2(cpm[ac[(ac.date == dsel) & (ac.genotype == "ctrl")].name].mean(axis=1))
    q = pd.qcut(lvl, 10, labels=False)
    other_ctrl = ac[(ac.date != dsel) & (ac.genotype == "ctrl")].name
    dev_h = np.log2(cpm[other_ctrl].mean(axis=1)) - np.log2(cpm[p12c].mean(axis=1))
    g = pd.DataFrame({"q": q, "dev_ac_all_ctrls": E.ctrl_dev_ac, "dev_ac_heldout_ctrls": dev_h}).groupby("q").mean()
    g["level_date"] = dsel
    rows.append(g.reset_index())
D = pd.concat(rows)
S = D.groupby("q")[["dev_ac_all_ctrls", "dev_ac_heldout_ctrls"]].mean()
S["difference"] = S.dev_ac_heldout_ctrls - S.dev_ac_all_ctrls
S.to_csv(sys.argv[1], sep="\t", float_format="%.6f")
print(S.round(3).to_string())
