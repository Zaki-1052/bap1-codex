# research/investigations/ub_composition/lab_trace/code/quiet_windows.py
"""Negative-control regions for the Figure 1J reimplementation: quiet chromatin windows.

Tiles each autosome into non-overlapping 2,750 bp windows (55 bins; the median width of the
220310 H3K27me3 late peak regions is 2,744 bp) whose every 50 bp bin is quiet_inter,
quiet_genic or unreadable in the control-defined label array (no control peak of any mark within 5 kb),
with at least half of the bins readable quiet. The laboratory reference hard-masks ~42% of autosomal
bases, so fully readable 2.75 kb windows are rare; unreadable bins carry little or no signal.
Samples 15,000 windows uniformly (seed 20261219) and sums the plotted rnorm tracks and the fragment
coverage over each, in the same format as trace_rnorm.py (region_sums_quietwin_<type>.tsv.gz).
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig

BIN, WBINS, N, SEED = 50, 55, 15000, 20261219
AUTOS = [f"chr{i}" for i in range(1, 20)]
LIBS = [f"Ctrl{i}" for i in range(1, 7)] + [f"Mut{i}" for i in range(1, 7)]
LABELS = "/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"
RNORM = "/data/rs_256/genomewide_plots/H2AK119ub{}.bw"
COUNTS = "/data2/codex/research/investigations/ub_composition/results/counts_H2AK119ubLate.tsv"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cov", default="/data2/codex/work/scratch/opus/lab_trace/cov")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    z = np.load(LABELS)
    cand = []
    for chrom in AUTOS:
        lab = z[f"lab_{chrom}"]
        q = (lab == 0) | (lab == 1)
        allowed = q | (lab == 7)
        nw = lab.size // WBINS
        ok = allowed[: nw * WBINS].reshape(nw, WBINS).all(axis=1) & (q[: nw * WBINS].reshape(nw, WBINS).mean(axis=1) >= 0.5)
        idx = np.nonzero(ok)[0]
        genic = (lab[: nw * WBINS].reshape(nw, WBINS)[idx] == 1).mean(axis=1)
        readable = q[: nw * WBINS].reshape(nw, WBINS)[idx].mean(axis=1)
        cand.append(pd.DataFrame({"chrom": chrom, "start": idx * WBINS * BIN, "end": (idx + 1) * WBINS * BIN, "frac_genic": genic, "frac_quiet_readable": readable}))
    cand = pd.concat(cand, ignore_index=True)
    rng = np.random.default_rng(SEED)
    win = cand.iloc[np.sort(rng.choice(len(cand), size=N, replace=False))].reset_index(drop=True)
    print("candidate windows", len(cand), "sampled", len(win), "mean genic fraction", round(win.frac_genic.mean(), 3),
          "mean readable quiet fraction", round(win.frac_quiet_readable.mean(), 3))

    counts = pd.read_csv(COUNTS, sep="\t")
    srr = {r.public_name.replace("H2AK119ubLate", ""): r.srr for r in counts.itertuples()}
    rn = pd.DataFrame(index=win.index, columns=LIBS, dtype=float)
    for l in LIBS:
        bw = pyBigWig.open(RNORM.format(l))
        # bins are 50 bp aligned and windows are bin aligned: base-level sum / 50 = sum of bin values
        rn[l] = [bw.stats(r.chrom, int(r.start), int(r.end), type="sum", exact=True)[0] / BIN for r in win.itertuples()]
    out = Path(a.out)
    pd.concat([win[["chrom", "start", "end"]], rn.fillna(0)], axis=1).to_csv(out / "region_sums_quietwin_rnorm.tsv.gz", sep="\t", index=False)
    for v in ["all", "q30u"]:
        fr = pd.DataFrame(index=win.index, columns=LIBS, dtype=float)
        for l in LIBS:
            f = np.load(Path(a.cov) / f"{srr[l]}_{v}.npz")
            vals = []
            for chrom, sub in win.groupby("chrom", sort=False):
                c = f[chrom].astype(np.int64)
                cs = np.concatenate([[0], np.cumsum(c)])
                b0 = (sub.start // BIN).to_numpy()
                b1 = (sub.end // BIN).to_numpy()
                vals.append(pd.Series(cs[b1] - cs[b0], index=sub.index))
            fr[l] = pd.concat(vals)
        pd.concat([win[["chrom", "start", "end"]], fr], axis=1).to_csv(out / f"region_sums_quietwin_frag_{v}.tsv.gz", sep="\t", index=False)
    win.to_csv(out / "quietwin_regions.tsv.gz", sep="\t", index=False)


if __name__ == "__main__":
    main()
