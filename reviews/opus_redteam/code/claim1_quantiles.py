# research/reviews/opus_redteam/code/claim1_quantiles.py
"""Claim 1 attack: what drives the lab-scale offset, and does it need the gained peaks?

Reads the 12 plotted adult H2AK119ub tracks (/data/rs_256/genomewide_plots/H2AK119ub{Ctrl,Mut}N.bw,
byte-identical to the lab's *_rnorm.bw) into 50 bp bins over readable autosomal bins (label != 7).
For any per-library statistic N (a quantile of some bin population), the offset that a normalization
equalising N would put between genotypes, relative to the equal-total (depth/share) scale, is

    off_N = mean over dates of [ mean_mut log2(T/N) - mean_ctrl log2(T/N) ]

where T is the track's total over readable autosomal bins. This is invariant to any per-library scale
factor, so the chained lab runs cancel. off_{p99 over all nonzero bins} must reproduce the lab offset.

Populations: all nonzero readable bins; bins outside DiffBind-up full peaks (+/-1 kb); bins outside all
control-defined peak classes and flanks (quiet only); control me3_only bins; control active bins;
control ub_other bins. Quantile levels 0.5 ... 0.999.
Also records the top-1% composition by control class on depth-equivalent scale.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig

BIN = 50
CHROMS = [f"chr{i}" for i in range(1, 20)]
LABELS = Path("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz")
TRACKS = Path("/data/rs_256/genomewide_plots")
UP = Path("/data2/codex/repos/early-modality/data/PI/adult/K119ub_fullpeak_up.bed")
DATES = {"1": "2023-09-27", "2": "2024-01-03", "3": "2024-07-25", "4": "2024-07-25", "5": "2025-05-14", "6": "2025-05-14"}
QS = [0.5, 0.75, 0.9, 0.95, 0.98, 0.99, 0.995, 0.999]
OUT = Path("/data2/codex/research/reviews/opus_redteam/results")


def bins(bw, ch, nb):
    out = np.zeros(nb, np.float32)
    iv = bw.intervals(ch)
    if not iv:
        return out
    a = np.array(iv, dtype=np.float64)
    s = a[:, 0].astype(np.int64) // BIN
    e = (a[:, 1].astype(np.int64) - 1) // BIN + 1
    rep = e - s
    idx = np.repeat(s, rep) + (np.arange(rep.sum()) - np.repeat(np.cumsum(rep) - rep, rep))
    idx = idx[idx < nb]
    out[idx] = np.repeat(a[:, 2], rep)[: idx.size]
    return out


def main():
    z = np.load(LABELS)
    up = pd.read_csv(UP, sep="\t", header=None, usecols=[0, 1, 2])
    labs, upmask = [], []
    for c in CHROMS:
        lab = z[f"lab_{c}"]
        m = np.zeros(lab.size, bool)
        for s, e in up[up[0] == c][[1, 2]].itertuples(index=False):
            m[max(0, (s - 1000) // BIN):(e + 1000) // BIN + 1] = True
        labs.append(lab)
        upmask.append(m)
    lab = np.concatenate(labs)
    upm = np.concatenate(upmask)
    readable = lab != 7
    lab_r = lab[readable]
    up_r = upm[readable]
    pops = {"all": np.ones(lab_r.size, bool), "outside_up": ~up_r, "quiet": (lab_r == 0) | (lab_r == 1),
            "me3_only": lab_r == 6, "active": lab_r == 4, "ub_other": lab_r == 3, "flank": lab_r == 2,
            "outside_up_and_active": (~up_r) & (lab_r != 4) & (lab_r != 2)}
    rows, comp = [], []
    names = [f"{g}{k}" for g in ["Ctrl", "Mut"] for k in range(1, 7)]
    V = {}
    for name in names:
        bw = pyBigWig.open(str(TRACKS / f"H2AK119ub{name}.bw"))
        V[name] = np.concatenate([bins(bw, c, z[f"lab_{c}"].size) for c in CHROMS])[readable]
        bw.close()
    # the lab script drops bins that are zero in all 12 samples: use that common (union-nonzero) set
    nz = np.zeros(lab_r.size, bool)
    for name in names:
        nz |= V[name] > 0
    print("union-nonzero readable bins", int(nz.sum()), "of", nz.size, file=sys.stderr)
    for name in names:
            g, k = name[:-1], name[-1]
            v = V[name]
            T = float(v.astype(np.float64).sum())
            r = {"lib": name, "genotype": g.lower(), "date": DATES[k], "T": T}
            for pn, pm in pops.items():
                x = v[pm & nz]
                for q, val in zip(QS, np.quantile(x, QS)):
                    r[f"{pn}_q{q}"] = float(val)
            rows.append(r)
            # composition of top 1% of union-nonzero bins
            thr = np.quantile(v[nz], 0.99)
            top = v >= thr
            cc = pd.Series(lab_r[top]).value_counts(normalize=True)
            comp.append({"lib": name, "thr": float(thr), "up_frac": float(up_r[top].mean()),
                         **{f"class{int(i)}": float(cc.get(i, 0)) for i in range(7)}})
            print(name, T, r["all_q0.99"], file=sys.stderr)
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "claim1_track_quantiles.tsv", sep="\t", index=False)
    pd.DataFrame(comp).to_csv(OUT / "claim1_top1pct_composition.tsv", sep="\t", index=False)
    # implied offsets
    off = []
    for col in [c for c in R.columns if "_q" in c] + ["T"]:
        per = []
        for d, g in R.groupby("date"):
            lt = np.log2(g["T"] / g[col]) if col != "T" else np.zeros(len(g))
            per.append(lt[g.genotype == "mut"].mean() - lt[g.genotype == "ctrl"].mean())
        off.append({"statistic": col, "offset_mean": np.mean(per), **{f"d{i}": p for i, p in enumerate(per)}})
    O = pd.DataFrame(off)
    O.to_csv(OUT / "claim1_implied_offsets.tsv", sep="\t", index=False)
    print(O.round(3).to_string())


if __name__ == "__main__":
    main()
