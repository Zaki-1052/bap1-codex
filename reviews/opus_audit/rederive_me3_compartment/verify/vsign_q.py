# research/reviews/opus_audit/rederive_me3_compartment/verify/vsign_q.py
"""F2 add-on, auditor-style PC1-sign split: cells are (distance stratum x unweighted PC1 quintile x PC1 sign);
A/B select cells by sign, so matching stays within quintile as in the auditor's grid (levels q, sign, ds).
Adult H2AK119ub and RING1B (half-pair files, as used by O3).

Counts per (class, distance stratum, sign) on the verifier labels; same estimator as vcontrast.py
(territory weights = me3_only 50 bp bins per cell; zero-filled, pseudocount 0.5; tot = readable with PC1).
Usage: python vsign.py LABELS.npz OUTDIR
"""
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

BIN = 50
CH = [f"chr{i}" for i in range(1, 20)]
HERE = Path(__file__).resolve().parent
PC1 = "/data2/codex/work/retained/contacts/pc1_bins.parquet"


def sign_labels(z):
    pc = pd.read_parquet(PC1, columns=["chrom", "start", "end", "adult_ctrl"])
    out = {}
    for c in CH:
        nb = z[f"cls__{c}"].size
        sg = np.full(nb, 2, np.uint8)       # 0 B (PC1<0), 1 A (PC1>0), 2 none or zero
        sub = pc[pc.chrom == c]
        for s0, e0, v in zip(sub.start.to_numpy(), sub.end.to_numpy(), sub.adult_ctrl.to_numpy()):
            if v != 0:
                sg[s0 // BIN:min(e0 // BIN, nb)] = 0 if v < 0 else 1
        out[c] = sg
    return out


def main(labfile, outdir):
    print("start", datetime.now(timezone.utc).isoformat(), flush=True)
    z = np.load(labfile)
    cls = {c: z[f"cls__{c}"] for c in CH}
    dist = {c: z[f"dist__{c}"] for c in CH}
    sg = sign_labels(z)
    qu = {c: z[f"qu__{c}"] for c in CH}
    terr = np.zeros((5, 6, 6, 3), np.int64)
    for c in CH:
        terr += np.bincount(((cls[c].astype(np.int64) * 6 + dist[c]) * 6 + qu[c]) * 3 + sg[c], minlength=540).reshape(5, 6, 6, 3)
    L = pd.read_csv(HERE / "libraries.tsv", sep="\t", dtype=str)
    L = L[L.assay.isin(["ub_adult", "ring1b_half"])]
    lg = {}
    for r in L.itertuples():
        t = pq.read_table(r.path, columns=["ch", "left", "span", "mapq"])
        ch = t.column("ch").to_numpy().astype(np.int64)
        left = t.column("left").to_numpy().astype(np.int64)
        span = t.column("span").to_numpy().astype(np.int64)
        keep = (t.column("mapq").to_numpy() >= 30) & (ch >= 1) & (ch <= 19)
        df = pd.DataFrame({"ch": ch[keep], "left": left[keep], "span": span[keep]}).drop_duplicates()
        k = np.zeros(540, np.int64)
        for i, c in enumerate(CH):
            s = df[df.ch == i + 1]
            b = np.minimum((s.left.to_numpy() + s.span.to_numpy() // 2) // BIN, cls[c].size - 1)
            k += np.bincount(((cls[c][b].astype(np.int64) * 6 + dist[c][b]) * 6 + qu[c][b]) * 3 + sg[c][b], minlength=540)
        k = k.reshape(5, 6, 6, 3)
        tot = k[:4, :, :5, :2].sum()
        lg[r.id] = np.log2((k[[0, 1], :, :5, :2] + 0.5) / tot)
        print(datetime.now(timezone.utc).isoformat(), r.id, int(len(df)), flush=True)
    ok = (terr[1, :, :5, :2] > 0) & (terr[0, :, :5, :2] > 0)
    W = terr[1, :, :5, :2].astype(float)
    rows = []
    for assay, x in L.groupby("assay"):
        for unit, ux in x.groupby("unit"):
            eff = (np.mean([lg[i] for i in ux[ux.genotype == "mut"].id], 0) - np.mean([lg[i] for i in ux[ux.genotype == "ctrl"].id], 0))
            d = eff[1] - eff[0]
            for side, col in [("B_sign", [0]), ("A_sign", [1]), ("all_sign", [0, 1])]:
                m = ok.copy()
                m[:, :, [j for j in range(2) if j not in col]] = False
                rows.append(dict(assay=assay, unit=unit, side=side, value=float(np.sum(d[m] * W[m]) / np.sum(W[m]))))
    R = pd.DataFrame(rows)
    R.to_csv(Path(outdir) / "f2_qsign_per_unit.tsv", sep="\t", index=False, float_format="%.6f")
    M = R.groupby(["assay", "side"]).value.agg(mean="mean", n_neg=lambda v: int((v < 0).sum()), n="size").reset_index()
    M.to_csv(Path(outdir) / "f2_qsign_means.tsv", sep="\t", index=False, float_format="%.6f")
    print(R.round(4).to_string(index=False))
    print(M.round(4).to_string(index=False))
    print("end", datetime.now(timezone.utc).isoformat(), flush=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
