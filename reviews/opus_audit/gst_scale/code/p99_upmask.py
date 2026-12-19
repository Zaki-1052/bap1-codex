# research/reviews/opus_audit/gst_scale/code/p99_upmask.py
"""Does the lab's UP-window set drive the adult percentile offset?

Recompute the lab rule on the 16 adult _norm tracks (the set normalized together; percentile_scale.py):
union-nonzero bins on chr1-19+X minus the manual mask, 99th percentile per track, nf = p99 / p99[ref].
Variants: (a) as the lab did, (b) also excluding bins overlapping the lab UP windows (FDR<0.05, Fold>0, all
chromosomes in MeCP2_annotated.txt) and (c) excluding bins overlapping any DiffBind window.
Reported: per-batch mean log2 nf (mut) - mean log2 nf (ctrl) = genotype offset the rule imposes (track
signal is divided by nf). Output: results/p99_upmask.tsv
"""
from pathlib import Path
import numpy as np, pandas as pd, pyBigWig

RES = Path(__file__).resolve().parents[1] / "results"
BINS = Path("/data2/codex/work/scratch/opus_audit/gst_scale/bins")
MASK = "/data2/codex/repos/mariner_hi-c/lab/pipeline-scripts/media_normalization/manual.mask.ultimate.bed"
ANN = "/data2/codex/repos/mariner_hi-c/peaks/mecp2/MeCP2_annotated.txt"
CH = [f"chr{i}" for i in range(1, 20)] + ["chrX"]
BIN = 50
lib = pd.read_csv(RES / "lib_table.tsv", sep="\t", dtype={"batch": str})
ad = lib[lib.stage == "adult"].reset_index(drop=True)
bw = pyBigWig.open(ad.rnorm_bw.iloc[0])
nb = {c: bw.chroms(c) // BIN + 1 for c in CH}
off = np.r_[0, np.cumsum([nb[c] for c in CH])]
OFF = {c: (off[i], off[i + 1]) for i, c in enumerate(CH)}
N = off[-1]


def interval_mask(df, c0, s0, e0, lab_style=False):
    m = np.zeros(N, dtype=bool)
    for c, s, e in zip(df[c0], df[s0], df[e0]):
        if c in OFF:
            o0, o1 = OFF[c]
            hi = (e // BIN + 1) if lab_style else ((e - 1) // BIN + 1)
            m[o0 + s // BIN: min(o0 + hi, o1)] = True
    return m


mk = pd.read_csv(MASK, sep="\t", header=None, usecols=[0, 1, 2], names=["c", "s", "e"])
lab_mask = interval_mask(mk, "c", "s", "e", lab_style=True)
pk = pd.read_csv(ANN, sep="\t", quoting=3, usecols=["seqnames", "start", "end", "Fold", "FDR"])
pk["a"] = pk.start - 1
up_mask = interval_mask(pk[(pk.FDR < 0.05) & (pk.Fold > 0)], "seqnames", "a", "end")
all_mask = interval_mask(pk, "seqnames", "a", "end")
print("bins: lab mask", int(lab_mask.sum()), "UP windows", int(up_mask.sum()), "all windows", int(all_mask.sum()), flush=True)

union = np.zeros(N, dtype=bool)
for t in ad.track:
    union |= np.load(BINS / f"{t}__norm.npy", mmap_mode="r") > 0
rows = []
for variant, excl in (("lab_rule", lab_mask), ("minus_UP_windows", lab_mask | up_mask), ("minus_all_windows", lab_mask | all_mask)):
    keep = union & ~excl
    p = {t: float(np.quantile(np.asarray(np.load(BINS / f"{t}__norm.npy", mmap_mode="r"))[keep], 0.99)) for t in ad.track}
    for r in ad.itertuples():
        rows.append(dict(variant=variant, track=r.track, batch=r.batch, genotype=r.genotype, kept_bins=int(keep.sum()), p99=p[r.track]))
    print(variant, "done", flush=True)
P = pd.DataFrame(rows)
nf = pd.read_csv(RES / "percentile_factors.tsv", sep="\t").set_index("track").nf_obs
P["nf_obs"] = P.track.map(nf)
out = []
for (variant, batch), s in P.groupby(["variant", "batch"]):
    l = np.log2(s.p99)
    lo = np.log2(s.nf_obs)
    out.append(dict(variant=variant, batch=batch,
                    offset_imposed_log2=-(l[s.genotype == "mut"].mean() - l[s.genotype == "ctrl"].mean()),
                    offset_from_observed_nf=-(lo[s.genotype == "mut"].mean() - lo[s.genotype == "ctrl"].mean())))
O = pd.DataFrame(out)
P.to_csv(RES / "p99_upmask_tracks.tsv", sep="\t", index=False)
O.to_csv(RES / "p99_upmask.tsv", sep="\t", index=False)
print(O.round(4).to_string())
