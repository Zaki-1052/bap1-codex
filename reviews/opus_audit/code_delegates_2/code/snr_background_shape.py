# research/reviews/opus_audit/code_delegates_2/code/snr_background_shape.py
"""Sensitivity of the signal-to-noise diagnostic (adj = log2(R_c / R_quiet)) to the assumed background shape.

The other_assays diagnostic assumes background reads fall on classes in proportion to readable territory.
Here the background shape g_c is replaced by the class x overlay (and Hox) shares of the cerebellar IgG
CUT&RUN coverage track (provenance partly unknown, see O5), and adj is recomputed for every pair.
Also reported: adj with quiet_inter or quiet_genic as the anchor instead of pooled quiet.
Inputs: results/recount_cells.tsv, results/recount_territory.tsv (this folder), the 50 bp label array,
/media/rs_256/anjali_tests/pearson_corr/IgG_aligned_reads_ctrl.bw (read-only).
"""
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig

HERE = Path("/data2/codex/research/reviews/opus_audit/code_delegates_2")
LABELS = "/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"
IGG = "/media/rs_256/anjali_tests/pearson_corr/IgG_aligned_reads_ctrl.bw"
CLS7 = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only"]
OV = ["none", "up", "down", "invariant"]
HOX = [(6, 52145589, 52270879), (11, 96184315, 96378255), (15, 102911102, 103046851), (2, 74658309, 74775141)]


def log(*a):
    print(datetime.now(timezone.utc).isoformat(), *a, flush=True)


def igg_cells():
    z = np.load(LABELS)
    bw = pyBigWig.open(IGG)
    cells = np.zeros(32)
    hox = 0.0
    for c in range(1, 20):
        lab = z[f"lab_chr{c}"].astype(np.int64)
        ovl = z[f"ovl_chr{c}"].astype(np.int64)
        n = lab.size
        x = np.zeros(n)
        iv = bw.intervals(f"chr{c}")
        if iv:
            a = np.array(iv, dtype=np.float64)
            s, e, v = a[:, 0].astype(np.int64), a[:, 1].astype(np.int64), a[:, 2]
            # bp-weighted signal per 50 bp bin (intervals can span bins)
            for k in range(0, len(s), 2_000_000):
                ss, ee, vv = s[k:k + 2_000_000], e[k:k + 2_000_000], v[k:k + 2_000_000]
                b0, b1 = ss // 50, (ee - 1) // 50
                nb = b1 - b0 + 1
                idx = np.repeat(b0, nb) + (np.arange(nb.sum()) - np.repeat(np.cumsum(nb) - nb, nb))
                lo = np.maximum(np.repeat(ss, nb), idx * 50)
                hi = np.minimum(np.repeat(ee, nb), (idx + 1) * 50)
                np.add.at(x, np.minimum(idx, n - 1), np.repeat(vv, nb) * (hi - lo))
        cells += np.bincount(lab * 4 + ovl, weights=x, minlength=32)
        for (hc, hs, he) in HOX:
            if hc == c:
                sl = slice(hs // 50, (he - 1) // 50 + 1)
                hox += float(x[sl][lab[sl] != 7].sum())
    cells = cells.reshape(8, 4)
    readable = cells[:7].sum()
    g = {f"{CLS7[i]}__{OV[j]}": cells[i, j] / readable for i in range(7) for j in range(4)}
    for i, c in enumerate(CLS7):
        g[c] = cells[i].sum() / readable
    g["quiet"] = g["quiet_inter"] + g["quiet_genic"]
    for j, o in enumerate(OV[1:], start=1):
        g[f"ov_{o}"] = cells[:, j].sum() / readable
    g["hox"] = hox / readable
    return g


def main():
    C = pd.read_csv(HERE / "results/recount_cells.tsv", sep="\t", dtype={"pair": str, "date": str})
    T = pd.read_csv(HERE / "results/recount_territory.tsv", sep="\t")
    rb = T.readable_bins.iloc[0]
    tb = {f"{r['class']}__{r.overlay}": r.bins for _, r in T.iterrows()}
    t = {k: tb[k] / rb for k in tb}
    for c in CLS7:
        t[c] = sum(t[f"{c}__{o}"] for o in OV)
    t["quiet"] = t["quiet_inter"] + t["quiet_genic"]
    for o in OV[1:]:
        t[f"ov_{o}"] = sum(tb[f"{c}__{o}"] for c in CLS7 + ["unreadable"]) / rb
    t["hox"] = T.hox_readable_bins.iloc[0] / rb
    g = igg_cells()
    log("IgG enrichment over territory:", {k: round(g[k] / t[k], 3) for k in
                                            ["quiet", "me3_only", "active", "bivalent", "ov_up", "ov_down", "hox",
                                             "me3_only__down", "me3_only__up", "bivalent__down"]})
    cells = {f"{c}__{o}": C[f"n_{c}__{o}"] for c in CLS7 for o in OV}
    tot = sum(cells.values())
    S = pd.DataFrame({k: v / tot for k, v in cells.items()})
    for c in CLS7:
        S[c] = sum(S[f"{c}__{o}"] for o in OV)
    S["quiet"] = S.quiet_inter + S.quiet_genic
    for o in OV[1:]:
        S[f"ov_{o}"] = sum(C[f"n_{c}__{o}"] for c in CLS7 + ["unreadable"]) / tot
    S["hox"] = C.n_hox / tot
    S = pd.concat([C[["assay", "sample", "genotype", "pair"]], S], axis=1)
    targets = ["me3_only", "ov_up", "ov_down", "hox", "bivalent", "active", "me3_only__down", "me3_only__up",
               "bivalent__down", "me3_only__none"]
    rows = []
    for (a, p), sub in S.groupby(["assay", "pair"]):
        c, m = sub[sub.genotype == "ctrl"].iloc[0], sub[sub.genotype == "mut"].iloc[0]
        for shape_name, sh in [("territory", t), ("igg_ctrl", g)]:
            for anchor in ["quiet", "quiet_inter", "quiet_genic"]:
                Rq = (m[anchor] - sh[anchor]) / (c[anchor] - sh[anchor])
                for k in targets:
                    e = c[k] / sh[k]
                    R = (m[k] - sh[k]) / (c[k] - sh[k])
                    rows.append(dict(assay=a, pair=p, shape=shape_name, anchor=anchor, cell=k, e_ctrl=e, R=R, R_anchor=Rq,
                                     adj=np.log2(R / Rq) if R > 0 and Rq > 0 else np.nan))
    D = pd.DataFrame(rows)
    D.to_csv(HERE / "results/snr_background_shape.tsv", sep="\t", index=False, float_format="%.5g")
    M = (D[D.e_ctrl >= 1.5].groupby(["assay", "cell", "shape", "anchor"]).adj
         .agg(["mean", "min", "max", "count"]).reset_index())
    M.to_csv(HERE / "results/snr_background_shape_means.tsv", sep="\t", index=False, float_format="%.4g")
    pd.set_option("display.width", 220)
    for a in ["RING1B_adult", "H3K27me3_adult", "H2AK119ub_adult_reference", "H2AK119ub_P12", "H3K27me3_P12"]:
        sub = M[M.assay == a].pivot_table(index="cell", columns=["shape", "anchor"], values="mean")
        print(f"\n=== {a}: mean adj over pairs with control enrichment >= 1.5")
        print(sub.round(3).to_string())


if __name__ == "__main__":
    main()
