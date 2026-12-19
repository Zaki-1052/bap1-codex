# research/reviews/opus_audit/gst_scale/code/percentile_scale.py
"""Percentile (rnorm) scale of the GST-MeCP2 tracks.

Inputs: 50 bp binned caches from track_cache.py (chr1-19 + chrX concatenated, order CH) for each library's
lab RPKM track (_norm.bw) and percentile track (_norm_rnorm.bw), plus the pooled MeCP2Ctrl.bw / MeCP2Mut.bw.

1. Observed per-track factor nf = norm / rnorm (rnorm = round(norm / nf, 2) in ap_master_normalization_v2.r);
   median of bin ratios where rnorm >= 1.
2. Normalization sets: for candidate groupings, apply the lab rule to the _norm tracks (chr1-19+X, drop bins
   zero in every library of the set, drop manual.mask.ultimate.bed bins s//50..e//50 as in the lab script,
   99th percentile, type-7 quantile as R's default) and predict nf = p99 / p99[reference]. The grouping whose
   prediction matches the observed nf identifies the set. Also reports p99 of the rnorm tracks within a set.
3. Totals over readable autosomal bins (Opus 50 bp label array, label < 7) for norm, rnorm and pooled tracks;
   mutant/control log2 offsets within collection batch.
4. Provenance of the pooled tracks: least-squares fit of pooled values on per-library rnorm / norm tracks.
Outputs: results/percentile_factors.tsv, results/percentile_groupings.tsv, results/track_totals.tsv,
         results/track_offsets.tsv, results/pooled_provenance.tsv
"""
from pathlib import Path
import numpy as np, pandas as pd, pyBigWig

RES = Path(__file__).resolve().parents[1] / "results"
BINS = Path("/data2/codex/work/scratch/opus_audit/gst_scale/bins")
MASK = "/data2/codex/repos/mariner_hi-c/lab/pipeline-scripts/media_normalization/manual.mask.ultimate.bed"
LABELS = "/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"
CH = [f"chr{i}" for i in range(1, 20)] + ["chrX"]
BIN = 50

lib = pd.read_csv(RES / "lib_table.tsv", sep="\t", dtype={"batch": str})
bw = pyBigWig.open(lib.rnorm_bw.iloc[0])
nb = {c: bw.chroms(c) // BIN + 1 for c in CH}
off = np.r_[0, np.cumsum([nb[c] for c in CH])]
OFF = {c: (off[i], off[i + 1]) for i, c in enumerate(CH)}
N = off[-1]


def arr(name):
    a = np.load(BINS / f"{name}.npy", mmap_mode="r")
    assert a.size == N, (name, a.size, N)
    return a


# manual mask (lab convention: bins V2 %/% 50 + 1 .. V3 %/% 50 + 1, 1-based inclusive)
mask = np.zeros(N, dtype=bool)
m = pd.read_csv(MASK, sep="\t", header=None, usecols=[0, 1, 2], names=["c", "s", "e"])
for r in m.itertuples():
    if r.c in OFF:
        o0, o1 = OFF[r.c]
        mask[o0 + r.s // BIN: min(o0 + r.e // BIN + 1, o1)] = True
print("mask bins", int(mask.sum()), flush=True)

# readable autosomal bins from the Opus label array
z = np.load(LABELS)
readable = np.zeros(N, dtype=bool)
for c in CH[:-1]:
    lab = z[f"lab_{c}"]; o0, o1 = OFF[c]; n = o1 - o0
    rd = (lab[:n] < 7) if lab.size >= n else np.r_[lab < 7, np.zeros(n - lab.size, bool)]
    readable[o0:o1] = rd
print("readable autosomal bins", int(readable.sum()), flush=True)

# 1. observed factors
fac = []
for r in lib.itertuples():
    no = arr(f"{r.track}__norm"); rn = arr(f"{r.track}__rnorm")
    sel = rn >= 1
    ratio = np.asarray(no[sel], dtype=np.float64) / np.asarray(rn[sel], dtype=np.float64)
    fac.append(dict(track=r.track, stage=r.stage, batch=r.batch, genotype=r.genotype,
                    nf_obs=float(np.median(ratio)), nf_q01=float(np.quantile(ratio, 0.01)),
                    nf_q99=float(np.quantile(ratio, 0.99)), n_bins=int(sel.sum())))
F = pd.DataFrame(fac)
print(F.to_string(), flush=True)

# 2. candidate normalization sets
lib["agebatch"] = lib.stage + "_" + lib.batch
groupings = {
    "batch": lib.batch,
    "age_batch": lib.agebatch,
    "adult_fall2025": np.where(lib.batch.isin(["250724", "250917"]), "fall2025", lib.agebatch),
    "adult_all": np.where(lib.stage == "adult", "adult", lib.agebatch),
    "all30": pd.Series("all", index=lib.index),
}
rows = []
for gname, g in groupings.items():
    g = pd.Series(np.asarray(g), index=lib.index)
    for key, idx in g.groupby(g).groups.items():
        sub = lib.loc[idx]
        for kind in ("norm", "rnorm"):
            union = np.zeros(N, dtype=bool)
            for t in sub.track:
                union |= np.asarray(arr(f"{t}__{kind}")) > 0
            keep = union & ~mask
            for t in sub.track:
                v = np.asarray(arr(f"{t}__{kind}"))[keep]
                rows.append(dict(grouping=gname, group=key, kind=kind, track=t, n_set=len(sub),
                                 kept_bins=int(keep.sum()), p99=float(np.quantile(v, 0.99))))
        print(gname, key, "done", flush=True)
G = pd.DataFrame(rows)
G.to_csv(RES / "percentile_groupings.tsv", sep="\t", index=False)

# predicted nf relative to each possible reference within the set; report the best reference
F = F.set_index("track")
pred = []
for (gname, key), s in G[G.kind == "norm"].groupby(["grouping", "group"]):
    s = s.set_index("track")
    best = None
    for ref in s.index:
        p = s.p99 / s.p99[ref]
        err = float(np.max(np.abs(np.log2(p / (F.loc[s.index, "nf_obs"] / F.loc[ref, "nf_obs"])))))
        if best is None or err < best[1]:
            best = (ref, err)
    rn = G[(G.grouping == gname) & (G.group == key) & (G.kind == "rnorm")].p99
    pred.append(dict(grouping=gname, group=key, n_set=len(s), best_reference=best[0],
                     max_abs_log2_error_relative_nf=best[1],
                     rnorm_p99_min=float(rn.min()), rnorm_p99_max=float(rn.max())))
P = pd.DataFrame(pred)
print(P.to_string(), flush=True)
P.to_csv(RES / "percentile_set_test.tsv", sep="\t", index=False)
F.reset_index().to_csv(RES / "percentile_factors.tsv", sep="\t", index=False)

# 3. totals over readable autosomal bins (sum of bin values x 50 bp)
tot = []
for r in lib.itertuples():
    for kind in ("norm", "rnorm"):
        a = arr(f"{r.track}__{kind}")
        tot.append(dict(track=r.track, stage=r.stage, batch=r.batch, genotype=r.genotype, kind=kind,
                        readable_total=float(np.asarray(a[readable], dtype=np.float64).sum() * BIN)))
for name in ("pooled_MeCP2Ctrl", "pooled_MeCP2Mut"):
    a = arr(name)
    tot.append(dict(track=name, stage="adult", batch="pooled", genotype="ctrl" if "Ctrl" in name else "mut",
                    kind="pooled", readable_total=float(np.asarray(a[readable], dtype=np.float64).sum() * BIN)))
T = pd.DataFrame(tot)
T.to_csv(RES / "track_totals.tsv", sep="\t", index=False)
o = []
for (stage, batch, kind), s in T.groupby(["stage", "batch", "kind"]):
    if set(s.genotype) != {"ctrl", "mut"}:
        continue
    o.append(dict(stage=stage, batch=batch, kind=kind, n_ctrl=int((s.genotype == "ctrl").sum()),
                  n_mut=int((s.genotype == "mut").sum()),
                  log2_mut_over_ctrl=float(np.log2(s[s.genotype == "mut"].readable_total.mean() /
                                                   s[s.genotype == "ctrl"].readable_total.mean()))))
O = pd.DataFrame(o)
O.to_csv(RES / "track_offsets.tsv", sep="\t", index=False)
print(O.to_string(), flush=True)

# 4. pooled provenance: chr19 bins where any track is nonzero
o0, o1 = OFF["chr19"]
for name, geno in (("pooled_MeCP2Ctrl", "ctrl"), ("pooled_MeCP2Mut", "mut")):
    y = np.asarray(arr(name)[o0:o1], dtype=np.float64)
    res = []
    cands = {
        "mean_rnorm_250917": lib[(lib.batch == "250917") & (lib.genotype == geno)].track,
        "mean_rnorm_fall2025": lib[lib.batch.isin(["250724", "250917"]) & (lib.genotype == geno)].track,
        "mean_rnorm_adult_all": lib[(lib.stage == "adult") & (lib.genotype == geno)].track,
        "mean_norm_250917": lib[(lib.batch == "250917") & (lib.genotype == geno)].track,
        "mean_norm_fall2025": lib[lib.batch.isin(["250724", "250917"]) & (lib.genotype == geno)].track,
        "mean_norm_adult_all": lib[(lib.stage == "adult") & (lib.genotype == geno)].track,
    }
    for cname, tracks in cands.items():
        kind = "rnorm" if "rnorm" in cname else "norm"
        X = np.vstack([np.asarray(arr(f"{t}__{kind}")[o0:o1], dtype=np.float64) for t in tracks])
        x = X.mean(axis=0)
        nz = (y > 0) | (x > 0)
        slope = float((x[nz] * y[nz]).sum() / (x[nz] ** 2).sum())
        resid = y[nz] - slope * x[nz]
        res.append(dict(pooled=name, candidate=cname, n_tracks=len(tracks), slope=slope,
                        r=float(np.corrcoef(x[nz], y[nz])[0, 1]),
                        rel_rmse=float(np.sqrt((resid ** 2).mean()) / y[nz].mean()),
                        max_abs_resid=float(np.abs(resid).max())))
    R = pd.DataFrame(res)
    print(R.to_string(), flush=True)
    R.to_csv(RES / f"pooled_provenance_{geno}.tsv", sep="\t", index=False)
print("done", flush=True)
