# research/reviews/opus_audit/docfix/verify/code/check_figure_data.py
"""Independent check of the regenerated Polycomb figure table (panel C on the three 260810 RING1B pairs).

1. Non-RING1B rows of results/figure_polycomb_data.tsv equal the pre-audit copy exactly (string compare).
2. Recompute panel C means/min/max from other_assays/results/unit_effects.tsv (pairs route, unique, pair units)
   and hox_pair_effects.tsv for units starting 260810_, and the 260430 sensitivity rows.
3. Compare the 260810 means with fix_rerun/results/ring1b_other_assays_all4_vs_260810.tsv where present.
4. Check that (3 x 260810 mean + 260430 value) / 4 equals the pre-audit four-pair mean.
Read only; writes nothing except stdout.
"""
import pandas as pd, numpy as np
R = "/data2/codex/research/investigations/ub_composition/"
cur = pd.read_csv(R + "results/figure_polycomb_data.tsv", sep="\t", dtype=str)
old = pd.read_csv(R + "results/superseded/figure_polycomb_data.tsv.preaudit", sep="\t", dtype=str)
isC = lambda d: d.panel.str.startswith("C ") | d.panel.str.startswith("Sensitivity")
a, b = cur[~isC(cur)].reset_index(drop=True), old[~isC(old)].reset_index(drop=True)
print("1. non-RING1B rows:", len(a), "current vs", len(b), "pre-audit; identical:", a.equals(b))
print("   total rows current/pre-audit:", len(cur), len(old), "; C rows unique by class:", cur[cur.panel.str.startswith("C ")]["class"].is_unique)

U = pd.read_csv(R + "other_assays/results/unit_effects.tsv", sep="\t", dtype={"unit": str})
U = U[(U.route == "pairs") & (U.dedup == "unique") & (U.unit_type == "pair") & (U.assay == "RING1B_adult")]
H = pd.read_csv(R + "other_assays/results/hox_pair_effects.tsv", sep="\t")
H = H[H.assay == "RING1B_adult"]
print("   RING1B units:", sorted(U.unit), "; Hox pairs:", sorted(H.pair))
lab = {"me3_only": "H3K27me3-only domains", "hox": "Hox clusters", "ov_down": "DiffBind H2AK119ub down",
       "ov_up": "DiffBind H2AK119ub up", "active": "Control active sites", "quiet": "Quiet chromatin"}
curC = cur[cur.panel.str.startswith("C ")].set_index("class")
curS = cur[cur.panel.str.startswith("Sensitivity")].set_index("class")
oldC = old[old.panel.str.startswith("C ")].set_index("class")
print("2-4. class | recomputed 260810 mean (min,max) | table | 260430 recomputed / table | (3m+p4)/4 vs pre-audit 4-pair")
ok = True
for c, l in lab.items():
    if c == "hox":
        k = H[H.pair.str.startswith("260810_")].log2_share_ratio.to_numpy(); d = H[~H.pair.str.startswith("260810_")].log2_share_ratio.to_numpy()
    else:
        k = U[U.unit.str.startswith("260810_")][c].to_numpy(float); d = U[~U.unit.str.startswith("260810_")][c].to_numpy(float)
    t = curC.loc[l]; s = curS.loc[l]
    m_ok = np.isclose(k.mean(), float(t["mean"]), atol=1e-12) and np.isclose(k.min(), float(t["min"])) and np.isclose(k.max(), float(t["max"])) and int(t.n_units) == 3
    s_ok = np.isclose(d.mean(), float(s["mean"])) and int(s.n_units) == 1
    four = (3 * k.mean() + d.mean()) / 4
    f_ok = np.isclose(four, float(oldC.loc[l, "mean"]), atol=1e-12)
    ok &= m_ok and s_ok and f_ok
    print(f"   {l:26s} {k.mean():+.4f} ({k.min():+.3f},{k.max():+.3f}) {float(t['mean']):+.4f} {m_ok} | {d.mean():+.4f}/{float(s['mean']):+.4f} {s_ok} | {four:+.4f} vs {float(oldC.loc[l,'mean']):+.4f} {f_ok}")
fr = pd.read_csv("/data2/codex/research/reviews/opus_audit/fix_rerun/results/ring1b_other_assays_all4_vs_260810.tsv", sep="\t")
print("3. fix_rerun ring1b_other_assays_all4_vs_260810.tsv:")
print(fr.to_string(index=False)[:3000])
print("ALL PANEL C CHECKS PASS:", ok)
