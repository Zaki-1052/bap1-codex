# research/reviews/opus_audit/norm_compare/verify/code/esc_two_truths.py
"""Score ESC methods against two calibrated definitions: ChIP-Rx with the input fly/mouse term (unit's truth)
and fly-only (IP fly reads alone). Method values: my recomputation (esc_recomputed.tsv: M5, M6a, M8 territory;
csif_verify.tsv: ChIPseqSpikeInFree 1 kb on my counts) plus the unit's ChIPseqSpikeInFree 5 kb / 10 kb rows
(not recomputed; marked source=unit)."""
from pathlib import Path

import pandas as pd

V = Path("/data2/codex/research/reviews/opus_audit/norm_compare/verify/results")
U = Path("/data2/codex/research/reviews/opus_audit/norm_compare/results")
e = pd.read_csv(V / "esc_recomputed.tsv", sep="\t")
truth = e[e.method.str.startswith("truth_rx_with")].set_index("mark")
fly = e[e.method == "truth_fly_only"].set_index("mark")
m = e[~e.method.str.startswith("truth")].assign(source="verify")
c = pd.read_csv(V / "csif_verify.tsv", sep="\t")
c = c[c.set.str.startswith("esc")]
for mk in ["H2AK119ub", "H3K27me3", "H3K36me2"]:
    s = c[c.set == f"esc_{mk}"].set_index("unit").S
    m = pd.concat([m, pd.DataFrame([dict(mark=mk, method="M7_csif_1kb", pair1=s["pair1"], pair2=s["pair2"], source="verify")])])
bs = pd.read_csv(U / "csif_binsize_offsets.tsv", sep="\t")
print(bs.head())
rows = []
for r in m.itertuples():
    rows.append(dict(mark=r.mark, method=r.method, source=r.source, pair1=r.pair1, pair2=r.pair2,
                     err_rx_p1=r.pair1 - truth.loc[r.mark, "pair1"], err_rx_p2=r.pair2 - truth.loc[r.mark, "pair2"],
                     err_fly_p1=r.pair1 - fly.loc[r.mark, "pair1"], err_fly_p2=r.pair2 - fly.loc[r.mark, "pair2"]))
for mk in ["H2AK119ub", "H3K27me3", "H3K36me2"]:
    rows.insert(0, dict(mark=mk, method="TRUTH rx with input / fly-only", source="verify",
                        pair1=f"{truth.loc[mk, 'pair1']:.3f} / {fly.loc[mk, 'pair1']:.3f}",
                        pair2=f"{truth.loc[mk, 'pair2']:.3f} / {fly.loc[mk, 'pair2']:.3f}"))
out = pd.DataFrame(rows)
out.to_csv(V / "esc_two_truths.tsv", sep="\t", index=False)
print(out.round(3).to_string())
