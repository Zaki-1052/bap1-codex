# research/reviews/opus_audit/code_delegates_2/code/half_fragments.py
"""Effect of research/code/opus/bam_fragments.py keeping only read-1 records with TLEN > 0.

That converter (used for work/retained/opus/fragments/, read by ub_composition/code/compartment_axis.py,
me3_selection_check.py and temporal_order/code/temporal.py) takes read-1 records of proper pairs (-f 66) and then
keeps TLEN > 0, i.e. only pairs whose read 1 is the leftmost mate. That drops about half of all pairs.
1. Orientation bias: in the full pairs.cpp parquets (other_assays inputs), split fragments by fwd_r1 (read 1 forward,
   equivalent to read 1 leftmost / TLEN > 0 for FR proper pairs) and compare class shares and pair effects of the two halves.
2. Direct comparison: pair effects from the opus half files versus the full files, same counting rule.
Libraries: RING1B (8), P12 H2AK119ub (8), P12 H3K27me3 (8).
"""
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

HERE = Path("/data2/codex/research/reviews/opus_audit/code_delegates_2")
OA = Path("/data2/codex/research/investigations/ub_composition/other_assays")
OPUS = Path("/data2/codex/work/retained/opus/fragments")
LABELS = "/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"
HOX = [(6, 52145589, 52270879), (11, 96184315, 96378255), (15, 102911102, 103046851), (2, 74658309, 74775141)]
RING = {"Ring1Bctrl1": "RING1B_260810_1_ctrl", "Ring1Bctrl2": "RING1B_260810_3_ctrl", "Ring1Bctrl3": "RING1B_260810_5_ctrl",
        "Ring1Bctrl4": "RING1B_260430_9_ctrl", "Ring1Bmut1": "RING1B_260810_2_mut", "Ring1Bmut2": "RING1B_260810_4_mut",
        "Ring1Bmut3": "RING1B_260810_6_mut", "Ring1Bmut4": "RING1B_260430_10_mut"}
KEYS = ["quiet", "me3_only", "active", "ov_up", "ov_down", "hox"]


def shares(t, lab, ovl):
    t = t[t.mapq >= 30].drop_duplicates(["ch", "left", "span"])
    mid = t.left.to_numpy(np.int64) + t.span.to_numpy(np.int64) // 2
    ch = t.ch.to_numpy()
    cls = np.zeros(8); ov = np.zeros(4); hox = 0
    for c in range(1, 20):
        s = ch == c
        b = np.minimum(mid[s] // 50, lab[c].size - 1)
        L = lab[c][b]
        cls += np.bincount(L, minlength=8)
        ov += np.bincount(ovl[c][b], minlength=4)
        for hc, hs, he in HOX:
            if hc == c:
                hox += int(((mid[s] >= hs) & (mid[s] < he) & (L != 7)).sum())
    tot = cls[:7].sum()
    return dict(quiet=(cls[0] + cls[1]) / tot, me3_only=cls[6] / tot, active=cls[4] / tot, ov_up=ov[1] / tot,
                ov_down=ov[2] / tot, hox=hox / tot, n=int(tot))


def main():
    z = np.load(LABELS)
    lab = {c: z[f"lab_chr{c}"] for c in range(1, 20)}
    ovl = {c: z[f"ovl_chr{c}"] for c in range(1, 20)}
    rows = []
    for m in ["RING1B_adult_pairs", "H2AK119ub_P12_pairs", "H3K27me3_P12_pairs"]:
        man = pd.read_csv(OA / f"manifests/{m}.tsv", sep="\t", dtype=str)
        for r in man.itertuples():
            full = pq.read_table(r.path, columns=["ch", "left", "span", "mapq", "fwd_r1"]).to_pandas()
            opus_name = RING.get(r.sample, r.sample)
            half = pq.read_table(OPUS / f"{opus_name}.parquet", columns=["ch", "left", "span", "mapq"]).to_pandas()
            for version, t in [("full", full), ("fwd_r1 half", full[full.fwd_r1 == 1]), ("rev_r1 half", full[full.fwd_r1 == 0]),
                               ("opus TLEN>0 file", half)]:
                rows.append(dict(assay=r.assay, sample=r.sample, genotype=r.genotype, pair=r.pair, version=version,
                                 rows=len(t), **shares(t, lab, ovl)))
            print(rows[-1], flush=True)
    S = pd.DataFrame(rows)
    S.to_csv(HERE / "results/half_fragments_shares.tsv", sep="\t", index=False, float_format="%.6g")
    eff = []
    for (a, p, v), g in S.groupby(["assay", "pair", "version"]):
        c, m = g[g.genotype == "ctrl"].iloc[0], g[g.genotype == "mut"].iloc[0]
        eff.append(dict(assay=a, pair=p, version=v, **{k: np.log2(m[k] / c[k]) for k in KEYS}))
    E = pd.DataFrame(eff)
    E.to_csv(HERE / "results/half_fragments_effects.tsv", sep="\t", index=False, float_format="%.5f")
    M = E.groupby(["assay", "version"])[KEYS].mean().round(4)
    print(M.to_string())
    full = E[E.version == "full"].set_index(["assay", "pair"])[KEYS]
    for v in ["fwd_r1 half", "rev_r1 half", "opus TLEN>0 file"]:
        d = (E[E.version == v].set_index(["assay", "pair"])[KEYS] - full).abs()
        print(f"max |pair effect difference| {v} vs full:", d.groupby(level=0).max().round(4).to_dict("index"))
    # share-level orientation bias: log2(fwd half share / rev half share) per library
    piv = S[S.version.isin(["fwd_r1 half", "rev_r1 half"])].pivot_table(index=["assay", "sample"], columns="version", values=KEYS)
    bias = pd.DataFrame({k: np.log2(piv[(k, "fwd_r1 half")] / piv[(k, "rev_r1 half")]) for k in KEYS})
    bias.to_csv(HERE / "results/half_fragments_orientation_bias.tsv", sep="\t", float_format="%.5f")
    print("log2 share fwd_r1 half / rev_r1 half, per library (range):")
    print(bias.agg(["min", "max"]).round(4).to_string())


if __name__ == "__main__":
    main()
