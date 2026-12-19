# research/reviews/opus_audit/code_delegates_1/verify/code/v4_distance_gradient.py
"""Verifier step V4: quiet intergenic H2AK119ub share change by distance to control H3K27ac (tests F5).

Independent implementation from my midpoint counts (V1). Bins: label 0 (quiet_inter) in the
primary's label array. Distance: from the bin centre to the nearest merged control H3K27ac
consensus interval (Epi/K27ac_ctrl.bed), computed here with searchsorted on merged intervals;
strata (5,10], (10,20], (20,50], (50,100], (100,200], (200,500], >500 kb (bins inside a peak
cannot be quiet). Restriction variants: none, and outside any DiffBind-tested adult full peak
(ovl == 0 in the label file, as in sensitivity/summarize_variants.py 'quiet_only_no_diffbind').
Effect per date: mean log2 share over mutants minus over controls, share = midpoints in
stratum / readable midpoints; reported as mean over the four collection dates.
"""
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

BIN = 50
V = Path("/data2/codex/work/scratch/opus_audit/code_delegates_1_verify")
LABELS = "/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"
AC = Path("/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/K27ac_ctrl.bed")
STATS = Path("/data2/codex/research/reviews/opus_audit/code_delegates_1/verify/results/v1_library_stats.tsv")
EDGES = np.array([0, 5000, 10000, 20000, 50000, 100000, 200000, 500000, np.iinfo(np.int64).max])
NAMES = ["<=5kb", "5-10kb", "10-20kb", "20-50kb", "50-100kb", "100-200kb", "200-500kb", ">500kb"]


def dist_to_peaks(nb, p):
    s = p.start.to_numpy(np.int64)
    e = p.end.to_numpy(np.int64)
    o = np.argsort(s)
    s, e = s[o], e[o]
    # merge
    ms, me = [s[0]], [e[0]]
    for a, b in zip(s[1:], e[1:]):
        if a <= me[-1]:
            me[-1] = max(me[-1], b)
        else:
            ms.append(a)
            me.append(b)
    ms, me = np.array(ms), np.array(me)
    c = np.arange(nb, dtype=np.int64) * BIN + BIN // 2
    j = np.searchsorted(ms, c, side="right")  # first interval starting right of centre
    big = np.iinfo(np.int64).max
    dl = np.where(j > 0, c - me[np.maximum(j - 1, 0)], big)
    dl = np.where(dl < 0, 0, dl)
    dr = np.where(j < len(ms), ms[np.minimum(j, len(ms) - 1)] - c, big)
    return np.minimum(dl, dr)


def main():
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "start", flush=True)
    lib = pd.read_csv(STATS, sep="\t")
    lib["genotype"] = np.where(lib.public_name.str.contains("Mut"), "mut", "ctrl")
    z = np.load(LABELS)
    ac = pd.read_csv(AC, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
    mids = [np.load(V / "mid" / f"{s}.npz") for s in lib.srr]
    tot = {("all", k): np.zeros(len(lib)) for k in NAMES}
    tot.update({("noDiffBind", k): np.zeros(len(lib)) for k in NAMES})
    terr = {key: 0 for key in tot}
    for i in range(1, 20):
        c = f"chr{i}"
        lab, ovl = z[f"lab_{c}"], z[f"ovl_{c}"]
        d = dist_to_peaks(lab.size, ac[ac.chrom == c])
        cls = np.searchsorted(EDGES, d, side="left") - 1  # (EDGES[k], EDGES[k+1]] -> k ; d==0 -> -1
        q = lab == 0
        arrs = [mz[c] for mz in mids]  # read each library's chromosome once
        for r, extra in [("all", np.ones_like(q)), ("noDiffBind", ovl == 0)]:
            for k, nm in enumerate(NAMES):
                m = q & extra & (cls == k)
                terr[(r, nm)] += int(m.sum())
                for j, a in enumerate(arrs):
                    tot[(r, nm)][j] += a[m].sum()
        print(c, flush=True)
    rows = []
    den = lib.n_readable_mid.to_numpy()
    for (r, nm), v in tot.items():
        sh = v / den
        per = []
        for dt, g in lib.groupby("collection_date"):
            mu = g.index[g.genotype == "mut"]
            ct = g.index[g.genotype == "ctrl"]
            per.append(np.log2(sh[mu]).mean() - np.log2(sh[ct]).mean())
        rows.append({"restriction": r, "distance": nm, "territory_Mb": terr[(r, nm)] * BIN / 1e6,
                     "mean_over_dates": float(np.mean(per)), "per_date": ";".join(f"{x:+.3f}" for x in per),
                     "n_dates_negative": int(sum(x < 0 for x in per))})
    out = pd.DataFrame(rows)
    out.to_csv(sys.argv[1], sep="\t", index=False)
    print(out.round(4).to_string(index=False))
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "done", flush=True)


if __name__ == "__main__":
    main()
