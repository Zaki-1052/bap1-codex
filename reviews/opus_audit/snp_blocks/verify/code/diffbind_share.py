# research/reviews/opus_audit/snp_blocks/verify/code/diffbind_share.py
"""Share of adult H2AK119ub DiffBind full peaks called 'up' inside chr8:46-69 / 49-69 versus genome 1 Mb windows with a
similar number of tested peaks (the auditor compared peaks per Mb only). Peaks assigned to 1 Mb windows by midpoint.
Comparator: all autosomal 1 Mb windows outside chr8:30-72, stratified by tested-peak count (matched on the 20-23 core
windows' own counts via nearest-count resampling). Also the per-window up share along chr8:30-80.
Usage: python diffbind_share.py <out_dir>
"""
import sys, time
import numpy as np, pandas as pd
from pathlib import Path
out = Path(sys.argv[1])
print("#", time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
parts = []
for k in ["up", "down", "invariant"]:
    b = pd.read_csv(f"/data2/codex/repos/early-modality/data/PI/adult/K119ub_fullpeak_{k}.bed", sep="\t", header=None, usecols=[0, 1, 2])
    b.columns = ["chrom", "s", "e"]; b["cls"] = k
    parts.append(b[b.chrom.str.match(r"^chr\d+$")])
B = pd.concat(parts)
B["mb"] = ((B.s + B.e) // 2) // 1_000_000
T = B.pivot_table(index=["chrom", "mb"], columns="cls", values="s", aggfunc="size", fill_value=0).reset_index()
T["n"] = T[["up", "down", "invariant"]].sum(1); T["up_share"] = T.up / T.n
c8 = T[(T.chrom == "chr8") & (T.mb >= 30) & (T.mb < 80)]
print("chr8 per-window peaks (mb: up/down/invariant):", " ".join(f"{r.mb}:{r.up}/{r.down}/{r.invariant}" for r in c8.itertuples()))
for lo, hi in [(46, 69), (49, 69), (32, 44), (69, 72)]:
    x = T[(T.chrom == "chr8") & (T.mb >= lo) & (T.mb < hi)]
    rest = T[~((T.chrom == "chr8") & (T.mb >= 30) & (T.mb < 72))]
    up_in, n_in = x.up.sum(), x.n.sum()
    # matched comparator: for each core window, genome windows (outside chr8:30-72) with the same tested-peak count (+-1)
    rng = np.random.default_rng(3)
    sims = []
    for _ in range(2000):
        u = nn = 0
        for r in x.itertuples():
            cand = rest[(rest.n >= r.n - 1) & (rest.n <= r.n + 1)]
            if len(cand) == 0: continue
            pick = cand.iloc[rng.integers(len(cand))]
            u += pick.up; nn += pick.n
        sims.append(u / nn if nn else np.nan)
    sims = np.array(sims)
    print(f"chr8:{lo}-{hi}: up {up_in}/{n_in} tested peaks = {up_in / n_in:.3f}; genome outside chr8:30-72 {rest.up.sum()}/{rest.n.sum()} = {rest.up.sum() / rest.n.sum():.3f};"
          f" count-matched windows: mean {np.nanmean(sims):.3f}, 2.5-97.5% {np.nanpercentile(sims, 2.5):.3f}-{np.nanpercentile(sims, 97.5):.3f}, P(sim >= obs) {np.mean(sims >= up_in / n_in):.4f}")
T.to_csv(out / "ub_diffbind_window_shares.tsv.gz", sep="\t", index=False, float_format="%.4g")
