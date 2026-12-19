# research/reviews/opus_redteam/code/claim1_gate.py
"""Claim 1 sanity gate on the lab's own bin set, plus non-circular counterfactuals.

Lab rule (backup_backupnormalization.r): chr1-19 + chrX at 50 bp, drop bins zero in all 12 tracks, drop bins
in manual.mask.ultimate.bed (1-based dx units [start%/%50+1, end%/%50+1] -> 0-based [start//50, end//50]),
then the 99th percentile (R type 7 == numpy linear) per track. If the plotted tracks are the outputs of that
rule, all 12 p99 values should be equal (lab_trace reports 8.49). The offset implied by equalising a statistic
N, relative to equal totals over readable autosomal bins, is mean_date[Δgenotype log2(T/N)].
Counterfactual populations are defined from control labels only (no DiffBind calls)."""
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig

BIN = 50
AUTO = [f"chr{i}" for i in range(1, 20)]
LABELS = Path("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz")
TRACKS = Path("/data/rs_256/genomewide_plots")
MASK = Path("/data2/codex/repos/mariner_hi-c/lab/pipeline-scripts/media_normalization/manual.mask.ultimate.bed")
DATES = {"1": "2023-09-27", "2": "2024-01-03", "3": "2024-07-25", "4": "2024-07-25", "5": "2025-05-14", "6": "2025-05-14"}
OUT = Path("/data2/codex/research/reviews/opus_redteam/results")


def bins(bw, ch):
    n = (bw.chroms(ch) + BIN - 1) // BIN
    out = np.zeros(n, np.float32)
    iv = bw.intervals(ch)
    if not iv:
        return out
    a = np.array(iv, dtype=np.float64)
    s = a[:, 0].astype(np.int64) // BIN
    e = (a[:, 1].astype(np.int64) - 1) // BIN + 1
    rep = e - s
    idx = np.repeat(s, rep) + (np.arange(rep.sum()) - np.repeat(np.cumsum(rep) - rep, rep))
    keep = idx < n
    out[idx[keep]] = np.repeat(a[:, 2], rep)[keep]
    return out


def main():
    names = [f"{g}{k}" for g in ["Ctrl", "Mut"] for k in range(1, 7)]
    z = np.load(LABELS)
    mask = pd.read_csv(MASK, sep="\t", header=None, usecols=[0, 1, 2])
    chroms = AUTO + ["chrX"]
    V = {n: [] for n in names}
    lab_parts, maskpart, isauto = [], [], []
    for c in chroms:
        for n in names:
            bw = pyBigWig.open(str(TRACKS / f"H2AK119ub{n}.bw"))
            V[n].append(bins(bw, c))
            bw.close()
        L = V[names[0]][-1].size
        m = np.zeros(L, bool)
        for s, e in mask[mask[0] == c][[1, 2]].itertuples(index=False):
            m[s // BIN:e // BIN + 1] = True
        maskpart.append(m)
        if c in AUTO:
            lab = z[f"lab_{c}"]
            lp = np.full(L, 7, np.int8)
            lp[:min(L, lab.size)] = lab[:min(L, lab.size)]
        else:
            lp = np.full(L, -1, np.int8)
        lab_parts.append(lp)
    lab = np.concatenate(lab_parts)
    msk = np.concatenate(maskpart)
    X = {n: np.concatenate(V[n]) for n in names}
    union = np.zeros(lab.size, bool)
    for n in names:
        union |= X[n] > 0
    labset = union & ~msk
    readable_auto = (lab >= 0) & (lab != 7)
    pops = {"lab_set_p99": labset,
            "lab_set_autosomes_excl_ctrl_active_flank_p99": labset & (lab >= 0) & (lab != 4) & (lab != 2),
            "lab_set_autosomes_excl_ctrl_active_flank_ubother_p99": labset & (lab >= 0) & ~np.isin(lab, [2, 3, 4]),
            "lab_set_ctrl_me3_only_p99": labset & (lab == 6),
            "lab_set_ctrl_ub_other_p99": labset & (lab == 3),
            "lab_set_ctrl_active_p99": labset & (lab == 4)}
    rows = []
    for n in names:
        r = {"lib": n, "genotype": n[:-1].lower(), "date": DATES[n[-1]],
             "T_readable_auto": float(X[n][readable_auto].astype(np.float64).sum())}
        for pn, pm in pops.items():
            r[pn] = float(np.quantile(X[n][pm], 0.99))
        rows.append(r)
    R = pd.DataFrame(rows)
    print(f"lab set: {int(labset.sum())} bins (union-nonzero {int(union.sum())}, masked {int((union & msk).sum())})")
    print(R[["lib", "lab_set_p99"]].to_string(index=False))
    off = []
    for col in ["T_readable_auto"] + list(pops):
        per = []
        for d, g in R.groupby("date"):
            lt = np.log2(g.T_readable_auto) if col == "T_readable_auto" else np.log2(g.T_readable_auto / g[col])
            per.append(lt[g.genotype == "mut"].mean() - lt[g.genotype == "ctrl"].mean())
        off.append({"statistic": "log2 total (lab offset)" if col == "T_readable_auto" else col,
                    "offset_mean": np.mean(per), **{d: p for d, p in zip(sorted(R.date.unique()), per)}})
    O = pd.DataFrame(off)
    print(O.round(3).to_string(index=False))
    R.to_csv(OUT / "claim1_gate_quantiles.tsv", sep="\t", index=False)
    O.to_csv(OUT / "claim1_gate_offsets.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
