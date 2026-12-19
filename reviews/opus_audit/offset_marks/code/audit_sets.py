# research/reviews/opus_audit/offset_marks/code/audit_sets.py
"""Per track set: the lab's 99th-percentile rule, track totals, and rnorm/base ratios.

Lab rule (master_files/*normalization.r, identical core in every variant; checked by code/rule_diff.sh):
  * 50 bp bins on chr1..chr19, chrX (bigwig intervals are 50 bp aligned; asserted here);
  * drop bins whose value is 0 in every track of the run (rowSums == 0);
  * drop bins hit by manual.mask.ultimate.bed, converted as V2 %/% 50 + 1 .. V3 %/% 50 + 1 (1-based,
    inclusive), i.e. 0-based bins s//50 .. e//50 inclusive;
  * z = quantile(x, .99) (R type 7 = numpy 'linear') per track; nf = z / z[1]; out = round(score / nf, 2).
So after a run every output track has p99 ~= z[1] on the run's bin set.

The run's membership is not recorded for most sets. Here the 'run' is the audited set (sets.tsv). Adding
tracks to a run only adds bins that are zero in the audited tracks, so p99 can shift slightly; the
identity test uses a 1% relative tolerance and also reports values at 2 decimals.

Exact quantile with bounded memory: per track, values below a floor t (the 0.90 quantile of that track's
kept chr1 bins) are only counted; values >= t are stored. The 0.99 order statistics are then recovered
exactly, provided count(values < t) <= floor(0.99 (N-1)) (asserted).

Totals (signal x bp):
  T_read  = 50 * sum of values over autosomal (chr1-19) bins with >= 25 non-N bases in the lab's
            hard-masked mm10 (readable_bins.py) -- the quantity Opus used;
  T_nonN  = sum of value x non-N bases over autosomal bins;
  T_auto  = 50 * sum over all autosomal bins;
  T_read_nomask = T_read excluding the lab's manual mask.
For tracks with a base (the input of the percentile run): the same totals on the base, and the per-bin
ratio rnorm/base on autosomal bins with base >= 1 (2-decimal rounding error <= 0.5%).
"""
import argparse, os, sys, time
import numpy as np, pandas as pd, pyBigWig

BIN = 50
CH = [f"chr{i}" for i in range(1, 20)] + ["chrX"]
AUTO = set(CH[:-1])
MASK = "/media/rs_256/normalization/master_files/manual.mask.ultimate.bed"


def ts():
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


def binned(bw, chrom, n, path):
    out = np.zeros(n, dtype=np.float32)
    iv = bw.intervals(chrom)
    if iv is None:
        return out
    a = np.asarray(iv, dtype=np.float64)
    s, e, v = a[:, 0].astype(np.int64), a[:, 1].astype(np.int64), a[:, 2]
    if np.any(s % BIN):
        raise SystemExit(f"non-aligned interval start in {path} {chrom}: {s[s % BIN != 0][:5]}")
    nb = (e - s + BIN - 1) // BIN
    idx = np.repeat(s // BIN, nb) + (np.arange(nb.sum()) - np.repeat(np.cumsum(nb) - nb, nb))
    if idx.size and idx.max() >= n:
        raise SystemExit(f"interval beyond chromosome in {path} {chrom}")
    out[idx] = np.repeat(v, nb).astype(np.float32)
    return out


class Quant:
    """Exact R type-7 0.99 quantile with values below a floor only counted."""

    def __init__(self):
        self.t = None; self.N = 0; self.below = 0; self.kept = []

    def add(self, x):
        if self.t is None:
            self.t = float(np.quantile(x.astype(np.float64), 0.90)) if x.size else 0.0
        self.N += x.size
        lo = x < self.t
        self.below += int(lo.sum())
        self.kept.append(x[~lo])

    def q99(self):
        r = 0.99 * (self.N - 1); k = int(np.floor(r)); h = r - k
        v = np.sort(np.concatenate(self.kept).astype(np.float64))
        j = k - self.below
        if j < 0 or j + 1 > v.size:
            raise SystemExit(f"quantile floor too high: below={self.below} k={k} kept={v.size}")
        hi = v[j + 1] if j + 1 < v.size else v[j]
        return v[j] + h * (hi - v[j])


def run_set(S, set_id, readable, mask, outdir, which):
    rows = S[S.set_id == set_id].reset_index(drop=True)
    paths = list(rows.path) if which == "plotted" else [p for p in rows.base_path]
    if which == "base" and any(p == "" for p in paths):
        raise SystemExit(f"{set_id}: base missing for some tracks")
    bws = [pyBigWig.open(p) for p in paths]
    k = len(paths)
    q = [Quant() for _ in range(k)]
    tot = {key: np.zeros(k) for key in ["T_read", "T_nonN", "T_auto", "T_read_nomask"]}
    lens0 = bws[0].chroms()
    nkept = 0
    for c in CH:
        L = lens0[c]
        for b, p in zip(bws, paths):
            if b.chroms(c) != L:
                raise SystemExit(f"{set_id}: chromosome length differs for {c} in {p}")
        n = (L + BIN - 1) // BIN
        M = np.vstack([binned(b, c, n, p) for b, p in zip(bws, paths)])
        keep = M.max(axis=0) > 0
        mm = mask[mask.c == c]
        lm = np.zeros(n, dtype=bool)
        for s, e in zip(mm.s, mm.e):
            lm[s // BIN: min(e // BIN, n - 1) + 1] = True
        keep &= ~lm
        nkept += int(keep.sum())
        for i in range(k):
            q[i].add(M[i, keep])
        if c in AUTO:
            nn = readable[c].astype(np.float64)
            if nn.size != n:
                raise SystemExit(f"readable bins length mismatch {c}: {nn.size} vs {n}")
            rd = nn >= 25
            Md = M.astype(np.float64)
            tot["T_read"] += Md[:, rd].sum(axis=1) * BIN
            tot["T_nonN"] += Md @ nn
            tot["T_auto"] += Md.sum(axis=1) * BIN
            tot["T_read_nomask"] += Md[:, rd & ~lm].sum(axis=1) * BIN
        print(f"{ts()} {set_id} {which} {c} bins={n} kept={int(keep.sum())}", flush=True)
    out = rows[["set_id", "track", "condition", "batch", "batch_sensitivity", "role"]].copy()
    out["which"] = which
    out["path"] = paths
    out["p99_lab_rule"] = [qq.q99() for qq in q]
    out["n_bins_kept"] = nkept
    for key, v in tot.items():
        out[key] = v
    return out


def ratio_stats(S, set_id, readable):
    """Per-bin rnorm/base ratio on autosomal bins with base >= 1."""
    rows = S[S.set_id == set_id].reset_index(drop=True)
    res = []
    for _, r in rows.iterrows():
        if not r.base_path:
            continue
        a, b = pyBigWig.open(r.path), pyBigWig.open(r.base_path)
        ratios = []
        for c in CH[:-1]:
            n = (a.chroms(c) + BIN - 1) // BIN
            x, y = binned(a, c, n, r.path), binned(b, c, n, r.base_path)
            ok = y >= 1
            ratios.append((x[ok].astype(np.float64) / y[ok]))
        R = np.concatenate(ratios)
        res.append(dict(set_id=set_id, track=r.track, n_bins_base_ge1=R.size, ratio_median=np.median(R),
                        ratio_p001=np.quantile(R, 0.001), ratio_p999=np.quantile(R, 0.999)))
    return pd.DataFrame(res)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sets", required=True)
    ap.add_argument("--readable", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("set_ids", nargs="+")
    a = ap.parse_args()
    S = pd.read_csv(a.sets, sep="\t", dtype=str).fillna("")
    rz = np.load(a.readable)
    readable = {c: rz[c] for c in CH}
    mask = pd.read_csv(MASK, sep="\t", header=None, usecols=[0, 1, 2], names=["c", "s", "e"])
    os.makedirs(a.outdir, exist_ok=True)
    for sid in a.set_ids:
        if sid not in set(S.set_id):
            raise SystemExit(f"unknown set {sid}")
        t0 = time.time()
        parts = [run_set(S, sid, readable, mask, a.outdir, "plotted")]
        if (S[S.set_id == sid].base_path != "").all():
            parts.append(run_set(S, sid, readable, mask, a.outdir, "base"))
            ratio_stats(S, sid, readable).to_csv(os.path.join(a.outdir, f"{sid}.ratio.tsv"), sep="\t", index=False)
        pd.concat(parts).to_csv(os.path.join(a.outdir, f"{sid}.tsv"), sep="\t", index=False)
        print(f"{ts()} {sid} finished in {time.time() - t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
