# research/reviews/opus_audit/gst_scale/verify/code/v_p99.py
"""Independent check that the 16 adult GST percentile (rnorm) tracks were normalized as one set (GS1 provenance).
Lab rule (ap_master_normalization_v2.r): 50 bp bins on chr1-19 + chrX, drop bins zero in every track of the set,
drop manual.mask.ultimate.bed bins (V2 %/% 50 + 1 .. V3 %/% 50 + 1, 1-based), 99th percentile (R type 7) per track,
nf = p99 / p99[reference]; rnorm = round(norm / nf, 2). If a set was normalized together, every rnorm track in it
has the same p99 over that set's union-nonzero, unmasked bins.
Bin values are read as the per-base value at each 0-based bin start (bigWig runs are 50 bp aligned); NaN -> 0.
Sets tested: all 16 adult; the 14 DiffBind libraries (250724 + 250917); 250917 alone.
Output: verify/results/v_p99.tsv
"""
from pathlib import Path
import numpy as np, pandas as pd, pyBigWig

OUT = Path(__file__).resolve().parents[1] / "results"
lib = pd.read_csv("/data2/codex/research/reviews/opus_audit/gst_scale/results/lib_table.tsv", sep="\t", dtype={"batch": str})
ad = lib[lib.stage == "adult"].reset_index(drop=True)
MASK = "/media/rs_256/normalization/master_files/manual.mask.ultimate.bed"
CH = [f"chr{i}" for i in range(1, 20)] + ["chrX"]
bw0 = pyBigWig.open(ad.rnorm_bw[0]); clen = {c: bw0.chroms(c) for c in CH}; bw0.close()
nb = {c: (clen[c] - 1) // 50 + 1 for c in CH}
off = np.r_[0, np.cumsum([nb[c] for c in CH])]; OFF = dict(zip(CH, off[:-1])); N = int(off[-1])
X = np.zeros((len(ad), N), dtype=np.float32)
for i, path in enumerate(ad.rnorm_bw):
    bw = pyBigWig.open(path)
    for c in CH:
        v = bw.values(c, 0, clen[c], numpy=True)[::50]
        v = np.nan_to_num(v, nan=0.0)
        X[i, OFF[c]:OFF[c] + v.size] = v
    bw.close()
    print(ad.track[i], "loaded", flush=True)
mask = np.zeros(N, bool)
m = pd.read_csv(MASK, sep="\t", header=None, usecols=[0, 1, 2])
for c, s, e in m.itertuples(index=False):
    if c in OFF:
        a = OFF[c] + s // 50; b = OFF[c] + e // 50 + 1          # 0-based bins s//50 .. e//50 inclusive
        mask[a:min(b, OFF[c] + nb[c])] = True
print("mask bins", int(mask.sum()), flush=True)
rows = []
sets = {"adult16": np.ones(len(ad), bool), "diffbind14": (ad.batch != "260404").to_numpy(),
        "b250917": (ad.batch == "250917").to_numpy()}
for name, sel in sets.items():
    keep = (X[sel] > 0).any(0) & ~mask
    for i in np.where(sel)[0]:
        rows.append(dict(set=name, track=ad.track[i], kept_bins=int(keep.sum()),
                         p99=float(np.quantile(X[i, keep], 0.99))))
    print(name, "done", flush=True)
R = pd.DataFrame(rows)
R.to_csv(OUT / "v_p99.tsv", sep="\t", index=False)
print(R.groupby("set").p99.agg(["count", "min", "max"]).to_string())
