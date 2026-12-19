# research/reviews/opus_audit/offset_marks/verify/code/totals.py
"""Independent verification of track totals, the lab 99th-percentile rule and Opus's original float32 totals.

Usage: python totals.py SET OUT_PREFIX   (SET in adult_ub adult_ac adult_me3 adult_zub adult_gst16 p12_ub p12_me3)

Per track (chr1-19 for totals):
  T_nonN      sum over bigWig intervals of value x (non-N bases in interval), float64. Readable = non-N base in the lab
              hard-masked FASTA (nruns.npz from nruns.py). This readable definition differs from Opus's and the auditor's.
  T_opusbins  50 x sum of bin values over Opus's readable bins (labels_50bp.npz lab<7), by interval arithmetic in float64.
  T_all       sum of value x interval length (all autosomal bases).
  T_opus_f32  (adult_ub/ac/me3 only) Opus's ORIGINAL code path from commit 4892769 line 51, re-implemented here:
              float32 bin matrix of all tracks of the mark, M[:, :rd.size][:, rd].sum(axis=1) * 50 per chromosome,
              accumulated in a float64 vector. Used only to test whether the stored readable_total values are float32 sums.
Lab rule p99 (backup_backupnormalization.r): 50 bp bins on chr1-19 + chrX; drop bins zero in every track of the run;
  drop manual-mask bins converted as in the R script (1-based s%/%50+1 .. e%/%50+1, i.e. 0-based s//50 .. e//50
  inclusive); quantile(x, .99) (R type 7 = numpy linear) in float64. Computed separately for each grouping (run
  membership) given in GROUPINGS."""
import sys, os, time
import numpy as np, pandas as pd, pyBigWig

BIN = 50
AUTO = [f"chr{i}" for i in range(1, 20)]
ALLC = AUTO + ["chrX"]
MASK = "/media/rs_256/normalization/master_files/manual.mask.ultimate.bed"
NRUNS = "/data2/codex/work/scratch/opus_audit/offset_marks_verify/nruns.npz"
LABELS = "/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"
META = "/data2/codex/research/investigations/fragments/results/public_metadata.tsv"
MANI = "/data2/codex/research/manifests/chromatin_tracks.tsv"
BAMMETA = "/data2/codex/research/investigations/variant/results/bam_metadata.tsv"
GP = "/data/rs_256/genomewide_plots"


def log(*a):
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), *a, flush=True)


def define_set(name):
    """Return DataFrame(track, path, genotype, batch, batch_alt) and groupings {name: [row indices]}."""
    meta = pd.read_csv(META, sep="\t", dtype=str).set_index("public_name")
    rows = []
    if name in ("adult_ub", "adult_ac"):
        mark, n = ("H2AK119ub", 6) if name == "adult_ub" else ("H3K27ac", 5)
        for G in ("Ctrl", "Mut"):
            for i in range(1, n + 1):
                pub = f"{mark}Late{G}{i}"
                rows.append(dict(track=f"{mark}{G}{i}.bw", path=f"{GP}/{mark}{G}{i}.bw", genotype=G.lower(),
                                 batch=meta.loc[pub, "collection_date"], batch_alt=""))
    elif name == "adult_me3":
        for g, G in (("ctrl", "Ctrl"), ("mut", "Mut")):
            for i in range(1, 5):
                swapped = {1: 2, 2: 1}.get(i, i)
                rows.append(dict(track=f"H3K27me3{g}{i}.bw", path=f"{GP}/H3K27me3{g}{i}.bw", genotype=g,
                                 batch=meta.loc[f"H3K27me3Late{G}{i}", "collection_date"],          # identity numbering
                                 batch_alt=meta.loc[f"H3K27me3Late{G}{swapped}", "collection_date"]))  # 1<->2 swapped
    else:
        m = pd.read_csv(MANI, sep="\t", dtype=str)
        sel = {"adult_zub": (m.stage == "adult") & (m.mark == "zub"),
               "adult_gst16": (m.stage == "adult") & (m.mark == "gst"),
               "p12_ub": (m.stage == "P12") & (m.mark == "ub"),
               "p12_me3": (m.stage == "P12") & (m.mark == "me3")}[name]
        m = m[sel]
        alt = {}
        if name == "adult_zub":
            b = pd.read_csv(BAMMETA, sep="\t", dtype=str).set_index("track")
            alt = {t: b.loc[t, "flowcell_lane"].split(":")[1] for t in m.track}
        for r in m.itertuples():
            rows.append(dict(track=r.track, path=r.path, genotype=r.condition, batch=r.batch, batch_alt=alt.get(r.track, "")))
    D = pd.DataFrame(rows)
    groupings = {"all": list(range(len(D)))}
    if name == "adult_gst16":
        for b in sorted(D.batch.unique()):
            groupings[f"batch_{b}"] = list(np.flatnonzero(D.batch.values == b))
    for p in D.path:
        if not os.path.exists(p):
            raise FileNotFoundError(p)
    return D, groupings


def intervals(bw, c):
    iv = bw.intervals(c)
    if iv is None:
        return np.zeros(0, np.int64), np.zeros(0, np.int64), np.zeros(0, np.float32)
    a = np.array(iv, dtype=np.float64)
    s, e, v = a[:, 0].astype(np.int64), a[:, 1].astype(np.int64), a[:, 2].astype(np.float32)
    if a[:, 2].astype(np.float32).astype(np.float64).tolist() != a[:, 2].tolist():
        raise ValueError("bigWig values not exactly float32")
    return s, e, v


def n_before(x, st, en):
    """Number of N bases at positions < x, given sorted N runs [st, en)."""
    cl = np.r_[0, np.cumsum(en - st)]
    k = np.searchsorted(st, x, side="left")
    part = np.where(k > 0, np.minimum(x - st[np.maximum(k - 1, 0)], (en - st)[np.maximum(k - 1, 0)]), 0)
    return cl[np.maximum(k - 1, 0)] * (k > 0) + np.where(k > 0, part, 0)


def to_bins(s, e, v, n):
    if s.size and (s % BIN).any():
        raise ValueError("interval start not 50 bp aligned")
    nb = (e - s + BIN - 1) // BIN
    out = np.zeros(n, np.float32)
    idx = np.repeat(s // BIN, nb) + (np.arange(nb.sum()) - np.repeat(np.cumsum(nb) - nb, nb))
    if idx.size and idx.max() >= n:
        raise ValueError("bin index beyond chromosome")
    out[idx] = np.repeat(v, nb)
    return out


def main(setname, outp):
    D, groupings = define_set(setname)
    log("set", setname, len(D), "tracks; groupings", {k: len(v) for k, v in groupings.items()})
    nr = np.load(NRUNS)
    lab = np.load(LABELS)
    mask = pd.read_csv(MASK, sep="\t", header=None, usecols=[0, 1, 2], names=["c", "s", "e"])
    bws = [pyBigWig.open(p) for p in D.path]
    K = len(D)
    T_nonN, T_ob, T_all, T_f32 = np.zeros(K), np.zeros(K), np.zeros(K), np.zeros(K)
    vals = {g: [[] for _ in range(K)] for g in groupings}
    nz_bins = np.zeros(K, np.int64)
    do_f32 = setname in ("adult_ub", "adult_ac", "adult_me3")
    for c in ALLC:
        L = bws[0].chroms(c)
        if any(b.chroms(c) != L for b in bws):
            raise ValueError(f"chromosome length mismatch {c}")
        n = L // BIN + 1  # same bin count as Opus's script (one possibly empty extra bin)
        M = np.zeros((K, n), np.float32)
        for k, b in enumerate(bws):
            s, e, v = intervals(b, c)
            M[k] = to_bins(s, e, v, n)
            if c in AUTO:
                vv = v.astype(np.float64)
                nonN = (e - s) - (n_before(e, nr[f"s_{c}"], nr[f"e_{c}"]) - n_before(s, nr[f"s_{c}"], nr[f"e_{c}"]))
                T_nonN[k] += float((vv * nonN).sum())
                T_all[k] += float((vv * (e - s)).sum())
                lb = lab[f"lab_{c}"]
                rdb = np.zeros(n, bool)
                m_ = min(n, lb.size)
                rdb[:m_] = lb[:m_] < 7
                cb = np.r_[0, np.cumsum(rdb)]
                nrb = cb[np.minimum((e + BIN - 1) // BIN, n)] - cb[s // BIN]
                T_ob[k] += float((vv * nrb).sum()) * BIN
        if do_f32 and c in AUTO:  # Opus's original float32 code path (commit 4892769, line 51)
            lb = lab[f"lab_{c}"]
            rd = lb[:n] < 7 if lb.size >= n else np.r_[lb < 7, np.zeros(n - lb.size, bool)]
            T_f32 += M[:, :rd.size][:, rd].sum(axis=1) * BIN
        mm = mask[mask.c == c]
        mbin = np.zeros(n, bool)
        for s0, e0 in zip(mm.s, mm.e):
            mbin[s0 // BIN: min(e0 // BIN, n - 1) + 1] = True  # lab conversion, inclusive end bin e//50
        for g, idx in groupings.items():
            keep = (M[idx].max(axis=0) > 0) & ~mbin
            for k in idx:
                vals[g][k].append(M[k, keep])
        nz_bins += (M > 0).sum(axis=1)
        log(c, "done")
    rows = []
    for k in range(K):
        r = dict(D.iloc[k])
        r.update(T_nonN=T_nonN[k], T_opusbins64=T_ob[k], T_all=T_all[k], nonzero_bins=int(nz_bins[k]))
        if do_f32:
            r["T_opus_f32"] = T_f32[k]
        for g, idx in groupings.items():
            if k in idx:
                x = np.concatenate(vals[g][k]).astype(np.float64)
                r[f"p99_{g}"] = float(np.quantile(x, 0.99))
                r[f"nbins_{g}"] = int(x.size)
        rows.append(r)
    out = pd.DataFrame(rows)
    out.to_csv(f"{outp}.tsv", sep="\t", index=False)
    log("wrote", f"{outp}.tsv")
    print(out.drop(columns=["path"]).to_string(index=False))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
