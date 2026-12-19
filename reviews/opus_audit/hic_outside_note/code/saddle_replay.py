# research/reviews/opus_audit/hic_outside_note/code/saddle_replay.py
"""Independent replay of the Fig 4D/4E genome-wide segregation ("self-association") scores.

Target: /data2/rs_256/hic/cool/paper/Figure4_development/results/F4DE_mark_selfassoc_dev.csv, which copies
mark_saddle/blacklist_masked/{adult,P13}/self_association_scores_25kb_corner10.csv (generator not on disk; the
20% version is blacklist_masked/*/saddle.py, which I read for the definition only).

Definition reproduced (from saddle.py; corner = 10%):
  * bins: 25 kb ICE coolers mark_saddle/{tp}/data/coolers/{ctrl,mut}_25kb.cool, autosomes only.
  * labels: mark signal track (blacklist-masked, NaN where masked) digitized into 40 quantile bins over
    qrange (0.025, 0.975) with np.digitize(right=False); top = labels 37..40, bottom = labels 1..4.
    fixedctrl: control labels for both genotypes; own: each genotype's own track.
  * trans O/E = balanced / expected_trans(chromA, chromB), expected = sum(balanced)/(nvalidA*nvalidB).
  * long-cis O/E = balanced / expected_cis smoothed per chromosome (cooltools log-smoothing, sigma 0.1), |i-j| >= 120 bins.
  * score = mean O/E over (top, top) pairs / mean O/E over (top, bottom) pairs, pooled genome-wide,
    zeros included, pairs with a NaN weight excluded.
This implementation streams the raw pixel table with h5py (no cooler/cooltools API) and computes corner sums
from per-chromosome(-pair) class totals; pair counts are computed combinatorially.
The cooltools log-smoothing function is loaded from its source file (shared component; unsmoothed also reported).
Usage: python saddle_replay.py <adult|P13> <outdir> [corner_bins, default 4 = top/bottom 10%; 8 = 20%]
"""
import importlib.util
import sys
import time

import h5py
import numpy as np
import pandas as pd
from scipy.signal import fftconvolve

TP, OUTDIR = sys.argv[1], sys.argv[2]
RES = 25_000
N_BINS, QLO, QHI = 40, 0.025, 0.975
CORNER = int(sys.argv[3]) if len(sys.argv) > 3 else 4
SUF = "" if CORNER == 4 else f"_corner{CORNER}"
MIN_LONGCIS = 3_000_000 // RES  # 120 bins
AUTOS = [f"chr{i}" for i in range(1, 20)]
BASE = "/data2/rs_256/hic/cool/cooltools/mark_saddle"
COOL = {c: f"{BASE}/{TP}/data/coolers/{c}_25kb.cool" for c in ("ctrl", "mut")}
TRACK = f"{BASE}/blacklist_masked/{TP}/signal_{{mark}}_{{cond}}_25kb.tsv"
MARKS = ["K119ub", "K27me3", "K27ac"]
CHUNK = 20_000_000
t0 = time.time()

spec = importlib.util.spec_from_file_location(
    "expected_smoothing",
    "/home/ubuntu/miniconda3/envs/cooltools/lib/python3.12/site-packages/cooltools/sandbox/expected_smoothing.py")
es = importlib.util.module_from_spec(spec); spec.loader.exec_module(es)


def log(msg):
    print(f"[{time.time() - t0:7.0f}s] {msg}", flush=True)


def load_bins(path):
    with h5py.File(path, "r") as h:
        names = [x.decode() if isinstance(x, bytes) else x for x in h["chroms/name"][:]]
        cid = h["bins/chrom"][:]
        start = h["bins/start"][:]
        w = h["bins/weight"][:].astype(np.float64)
        assert not h["bins/weight"].attrs.get("divisive_weights", False)
    chrom = np.array(names)[cid]
    return chrom, start, w


def labels_for(chrom, start, mark, cond):
    t = pd.read_csv(TRACK.format(mark=mark, cond=cond), sep="\t")
    key = pd.Series(np.arange(len(chrom)), index=pd.MultiIndex.from_arrays([chrom, start]))
    idx = key.reindex(pd.MultiIndex.from_arrays([t.chrom.to_numpy(), t.start.to_numpy()])).to_numpy()
    assert not np.isnan(idx.astype(float)).any(), "track bin missing from cooler"
    val = np.full(len(chrom), np.nan)
    val[idx.astype(int)] = t["value"].to_numpy(float)
    edges = np.nanpercentile(val, np.linspace(QLO, QHI, N_BINS + 1) * 100)
    lab = np.digitize(val, edges, right=False)
    lab[np.isnan(val)] = -1
    return lab, edges


def classes(lab):
    cls = np.zeros(len(lab), np.int8)  # 0 other, 1 top, 2 bottom
    cls[(lab >= N_BINS - CORNER + 1) & (lab <= N_BINS)] = 1
    cls[(lab >= 1) & (lab <= CORNER)] = 2
    return cls


def ordered_pair_count_by_diag(x, y):
    """For indicator vectors x, y on one chromosome: number of ordered pairs (i in x, j in y) with |i - j| = d,
    for d = 0..n-1 (both orientations: j - i = d and i - j = d; d = 0 counted once)."""
    n = len(x)
    xy = np.rint(fftconvolve(y, x[::-1])[n - 1:])   # sum_i x_i y_{i+d}
    yx = np.rint(fftconvolve(x, y[::-1])[n - 1:])   # sum_i y_i x_{i+d}
    out = xy + yx
    out[0] = xy[0]
    return out


chrom_c, start_c, w_ctrl = load_bins(COOL["ctrl"])
chrom_m, start_m, w_mut = load_bins(COOL["mut"])
assert (chrom_c == chrom_m).all() and (start_c == start_m).all()
chrom, start = chrom_c, start_c
auto = np.isin(chrom, AUTOS)
chrom_idx = np.full(len(chrom), -1, np.int16)
for k, c in enumerate(AUTOS):
    chrom_idx[chrom == c] = k
nC = len(AUTOS)

LAB = {}
EDGES = []
for mark in MARKS:
    for cond in ("ctrl", "mut"):
        lab, edges = labels_for(chrom, start, mark, cond)
        LAB[(mark, cond)] = classes(lab)
        EDGES.append(dict(mark=mark, cond=cond, n_top=int((LAB[(mark, cond)] == 1).sum()),
                          n_bot=int((LAB[(mark, cond)] == 2).sum()), n_nan=int((lab == -1).sum()),
                          edge_lo=edges[0], edge_bot4=edges[CORNER], edge_top37=edges[N_BINS - CORNER], edge_hi=edges[-1]))
pd.DataFrame(EDGES).to_csv(f"{OUTDIR}/labels_{TP}{SUF}.tsv", sep="\t", index=False)
log(f"labels built: {pd.DataFrame(EDGES).to_string(index=False)}")

rows = []
for cond, w in (("ctrl", w_ctrl), ("mut", w_mut)):
    valid = auto & np.isfinite(w)
    # partitions: fixedctrl uses ctrl labels; own uses this genotype's labels
    part_lab = {(m, "fixedctrl"): LAB[(m, "ctrl")] for m in MARKS}
    part_lab.update({(m, "own"): LAB[(m, cond)] for m in MARKS})
    keys = list(part_lab)
    # trans accumulators per chromosome pair (unordered, a<b) of balanced sums by class pair
    tr_total = np.zeros((nC, nC))
    tr_cls = {k: np.zeros((nC, nC, 3, 3)) for k in keys}
    # cis accumulators: per chromosome per diagonal total; per class pair sums need O/E so keep raw per (chrom, diag)
    maxd = int(pd.Series(chrom[auto]).value_counts().max())
    cis_diag = np.zeros((nC, maxd))
    cis_cls_diag = {k: np.zeros((nC, maxd, 3, 3)) for k in keys}  # summed balanced by (chrom, d, cls_i, cls_j), d>=MIN
    with h5py.File(COOL[cond], "r") as h:
        n = h["pixels/bin1_id"].shape[0]
        for lo in range(0, n, CHUNK):
            b1 = h["pixels/bin1_id"][lo:lo + CHUNK].astype(np.int64)
            b2 = h["pixels/bin2_id"][lo:lo + CHUNK].astype(np.int64)
            cnt = h["pixels/count"][lo:lo + CHUNK].astype(np.float64)
            ok = valid[b1] & valid[b2]
            b1, b2, cnt = b1[ok], b2[ok], cnt[ok]
            bal = cnt * w[b1] * w[b2]
            c1, c2 = chrom_idx[b1].astype(np.int64), chrom_idx[b2].astype(np.int64)
            tr = c1 != c2
            # trans
            a, b, v = np.minimum(c1[tr], c2[tr]), np.maximum(c1[tr], c2[tr]), bal[tr]
            tr_total += np.bincount(a * nC + b, weights=v, minlength=nC * nC).reshape(nC, nC)
            # cis
            cs = ~tr
            cc, d, vc = c1[cs], (b2[cs] - b1[cs]), bal[cs]
            cis_diag += np.bincount(cc * maxd + d, weights=vc, minlength=nC * maxd).reshape(nC, maxd)
            far = d >= MIN_LONGCIS
            ccf, df_, vcf, i1f, i2f = cc[far], d[far], vc[far], b1[cs][far], b2[cs][far]
            for k in keys:
                L = part_lab[k]
                # trans: order class by the lower chromosome index to keep (a,b) orientation consistent
                l1, l2 = L[b1[tr]].astype(np.int64), L[b2[tr]].astype(np.int64)
                swap = c1[tr] > c2[tr]
                la, lb = np.where(swap, l2, l1), np.where(swap, l1, l2)
                idx = ((a * nC + b) * 3 + la) * 3 + lb
                tr_cls[k] += np.bincount(idx, weights=v, minlength=nC * nC * 9).reshape(nC, nC, 3, 3)
                m1, m2 = L[i1f].astype(np.int64), L[i2f].astype(np.int64)
                idx = ((ccf * maxd + df_) * 3 + m1) * 3 + m2
                cis_cls_diag[k] += np.bincount(idx, weights=vcf, minlength=nC * maxd * 9).reshape(nC, maxd, 3, 3)
            log(f"{cond}: pixels {lo + len(ok)}/{n}")
    nvalid_chrom = np.array([valid[chrom_idx == k].sum() for k in range(nC)], float)
    # trans expected per chromosome pair
    E_tr = tr_total / np.outer(nvalid_chrom, nvalid_chrom)
    # cis expected: per chromosome per diagonal, n_valid via autocorrelation of the valid mask
    E_cis_raw, E_cis_sm = {}, {}
    for k in range(nC):
        vm = valid[chrom_idx == k].astype(float)
        nv = np.rint(fftconvolve(vm, vm[::-1])[len(vm) - 1:]).astype(float)   # n_valid(d), d = 0..n-1
        sums = cis_diag[k, :len(vm)].copy()
        nv_ = nv.copy()
        sums[:2] = np.nan; nv_[:2] = np.nan   # ignore_diags = 2
        with np.errstate(divide="ignore", invalid="ignore"):
            E_cis_raw[k] = sums / nv_
        cvd = pd.DataFrame({"dist": np.arange(len(vm)), "n_valid": nv_, "balanced.sum": sums})
        sm = es._smooth_cvd_group(cvd, 0.1, 5, 10, cols={"dist": "dist", "n_pixels": "n_valid",
                                                         "n_contacts": "balanced.sum", "output_prefix": "balanced.avg"},
                                  suffix=".smoothed")
        E_cis_sm[k] = sm["balanced.avg.smoothed"].to_numpy()
    for k in keys:
        mark, part = k
        L = part_lab[k]
        # ---- trans ----
        S = np.zeros(3); C = np.zeros(3)   # hh, hl(+lh), unused
        for a in range(nC):
            for b in range(a + 1, nC):
                M = tr_cls[k][a, b] / E_tr[a, b]
                ta = ((L == 1) & valid & (chrom_idx == a)).sum(); ba = ((L == 2) & valid & (chrom_idx == a)).sum()
                tb = ((L == 1) & valid & (chrom_idx == b)).sum(); bb = ((L == 2) & valid & (chrom_idx == b)).sum()
                S[0] += M[1, 1]; C[0] += ta * tb
                S[1] += M[1, 2] + M[2, 1]; C[1] += ta * bb + ba * tb
        score_tr = (S[0] / C[0]) / (S[1] / C[1])
        # ---- long-cis ----
        res = {}
        unusable_far = {}
        for ename, Ed in (("smoothed", E_cis_sm), ("unsmoothed", E_cis_raw)):
            Sh = Sl = Ch = Cl = 0.0
            for c in range(nC):
                sel = chrom_idx == c
                off = np.flatnonzero(sel)[0]
                E = Ed[c]
                dd = np.arange(len(E))
                with np.errstate(invalid="ignore"):
                    usable = (dd >= MIN_LONGCIS) & np.isfinite(E) & (E > 0)
                unusable_far[(ename, c)] = int(((dd >= MIN_LONGCIS) & ~usable).sum())
                Mh = cis_cls_diag[k][c, :len(E), 1, 1][usable] / E[usable]
                Ml = (cis_cls_diag[k][c, :len(E), 1, 2] + cis_cls_diag[k][c, :len(E), 2, 1])[usable] / E[usable]
                Sh += 2 * Mh.sum(); Sl += Ml.sum()
                xt = (valid & (L == 1))[sel].astype(float)
                xb = (valid & (L == 2))[sel].astype(float)
                Ch += ordered_pair_count_by_diag(xt, xt)[usable].sum()
                Cl += ordered_pair_count_by_diag(xt, xb)[usable].sum()  # unordered top-bottom pairs = (top row, bottom col) ordered pairs
            res[ename] = (Sh / Ch) / (Sl / Cl)
        rows.append(dict(timepoint=TP, cond=cond, mark=mark, partition=part, trans=score_tr,
                         longcis_smoothed=res["smoothed"], longcis_unsmoothed=res["unsmoothed"],
                         unusable_far_diags_smoothed=sum(v for (e, _), v in unusable_far.items() if e == "smoothed"),
                         unusable_far_diags_unsmoothed=sum(v for (e, _), v in unusable_far.items() if e == "unsmoothed")))
        log(f"{cond} {mark} {part}: trans {score_tr:.4f} longcis(sm) {res['smoothed']:.4f} (raw {res['unsmoothed']:.4f})")

out = pd.DataFrame(rows)
out.to_csv(f"{OUTDIR}/replay_scores_{TP}{SUF}.tsv", sep="\t", index=False)
log("done")
