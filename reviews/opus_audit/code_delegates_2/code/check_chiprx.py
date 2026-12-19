# research/reviews/opus_audit/code_delegates_2/code/check_chiprx.py
"""Check the ChIP-Rx scale used by esc_control against its stated formula, and the effect of its input term.

rx_factor should equal 1e6 * fly(input) / (fly(IP) * mouse(input)) = 1e6 / (fly(IP) * control_ratio), with
control_ratio = mouse(input) / fly(input) taken from the genotype's single input (GSM4958823 WT, GSM4958824 KO).
Also recomputes, from esc_control/results/pair_effects.tsv (mode all, mask esc), the KO/WT log2 change of
me3_only, quiet and the readable total under (a) ChIP-Rx with input term and (b) IP fly only, plus the input
term itself, log2(control_ratio_WT / control_ratio_KO).
"""
from pathlib import Path

import numpy as np
import pandas as pd

S = pd.read_csv("/data2/codex/research/investigations/polycomb/results/conway_ev_scales.tsv", sep="\t")
PE = pd.read_csv("/data2/codex/research/investigations/ub_composition/esc_control/results/pair_effects.tsv", sep="\t")
OUT = Path("/data2/codex/research/reviews/opus_audit/code_delegates_2/results")

inp = S[S.mark == "input"].set_index("cell")
rows = []
for r in S.itertuples():
    i = inp.loc[r.cell]
    cr = i.mouse_only / i.fly_only
    rx = 1e6 * i.fly_only / (r.fly_only * i.mouse_only)
    rows.append(dict(gsm=r.gsm, cell=r.cell, mark=r.mark, rep=r.rep, input_gsm=r.input_gsm, expected_input=i.gsm,
                     control_ratio=r.control_ratio, control_ratio_recomputed=cr, rx_factor=r.rx_factor,
                     rx_factor_recomputed=rx, rel_diff=abs(rx / r.rx_factor - 1)))
D = pd.DataFrame(rows)
D.to_csv(OUT / "chiprx_factor_check.tsv", sep="\t", index=False, float_format="%.8g")
print(D.to_string(index=False))
assert (D.input_gsm == D.expected_input).all(), "input assignment differs"
assert D.rel_diff.max() < 1e-9, "rx_factor differs from formula"
term = np.log2(inp.loc["vec_wt"].mouse_only / inp.loc["vec_wt"].fly_only) - np.log2(inp.loc["vec_ko"].mouse_only / inp.loc["vec_ko"].fly_only)
print(f"\ninput term added to every KO/WT log2 change: {term:+.4f}")
p = PE[(PE["mode"] == "all") & (PE["mask"] == "esc") & PE.group.isin(["me3_only", "quiet", "active", "readable"])]
t = p.pivot_table(index=["mark", "group"], columns="pair", values=["log2_rx", "log2_fly", "log2_share"])
t.to_csv(OUT / "chiprx_input_term_effects.tsv", sep="\t", float_format="%.4f")
print(t.round(3).to_string())
chk = (p.log2_rx - p.log2_fly - term).abs().max()
print(f"max |log2_rx - log2_fly - input term| = {chk:.2e}")
