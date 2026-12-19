# research/investigations/ub_composition/specific/code/specific.py
"""Size specific H2AK119ub losses (and gains) at control H3K27me3 domains beyond the shift of the
surrounding chromatin, using held-out collection dates. Version 2 (run 4 onward); the global-only
run-3 version and outputs are archived in ../results/archive_run3_global_only/.

Units and definitions
- Fragments: unique MAPQ>=30 autosomal fragments, 50 bp midpoint bins (cache_bins.py; reproduces
  ../../results/counts_H2AK119ubLate.tsv exactly).
- Readable bins: label class 0-6. Region counts use readable bins only; denominators are each
  library's readable total. Regions at bin resolution: [start, end) -> bins start//50 .. (end-1)//50.
- Excluded from every quiet reference and from null placement: Math1-Cre artifact regions and the lab
  blacklist 250123blacklist.bed (both were subtracted from the lab's control peaks, so the label
  arrays paint them as quiet).
- Counts pooled within genotype within collection date (4 dates; 1v1, 1v1, 2v2, 2v2).
- Each region carries a per-date reference offset O_d (log2 mutant/control share of a reference):
    q01        all quiet chromatin (classes 0+1)                  [the "block shift"]
    q0         intergenic quiet only (class 0)
    local250   quiet bins (0+1) within +-250 kb of the region, excluding the region +-5 kb
    local1000  the same within +-1 Mb
- Per-region excess  e_d = log2((m/Nm + p)/(c/Nc + p)) - O_d, p = one fragment at the date's mean depth.
- Set excess on date d = log2( sum m / sum c*(Nm/Nc)*2^O_d ) over the set (observed over expected
  mutant fragments); equals the pooled share ratio minus O_d when O_d is constant. No pseudocount.
- Selection uses only the two selection dates; held-out values average the other two dates equally.
- T: genotype-symmetric depth-normalised abundance over all dates (fragments per 1e7, mean of 8 pools).
Null models
- primary: quiet windows (L quiet bins inside one run of quiet-or-unreadable bins), L = readable bp of
  the matched peak * k / 50, k = universe density / quiet density (all libraries). Reweighted to the
  peaks' T deciles ("Tmatched"). Local offsets for windows exclude the window +-5 kb.
- samewidth: k = 1.
- binomial: each region's own per-date totals resampled with the mutant fraction implied by zero excess
  against the region's own offset (pure counting noise).
"""
import argparse
import itertools
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

BIN = 50
CHROMS = [f"chr{i}" for i in range(1, 20)]
LABELS = Path("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz")
BINDIR = Path("/data2/codex/work/scratch/opus/specific/bins")
SCRATCH = Path("/data2/codex/work/scratch/opus/specific")
EPI = Path("/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi")
PI = Path("/data2/codex/repos/early-modality/data/PI/adult")
CRE = Path("/data2/codex/repos/mariner_hi-c/tads/cre_artifact_blacklist.bed")
BLACKLIST = Path("/data2/rs_256/workdir/Func_annotation_v2/250123blacklist.bed")
DATES = ["2023-09-27", "2024-01-03", "2024-07-25", "2025-05-14"]
LIBS = {  # name: (srr, genotype, date)
    "Mut1": ("SRR37101568", "mut", "2023-09-27"), "Ctrl1": ("SRR37101575", "ctrl", "2023-09-27"),
    "Mut2": ("SRR37101567", "mut", "2024-01-03"), "Ctrl2": ("SRR37101574", "ctrl", "2024-01-03"),
    "Mut3": ("SRR37101566", "mut", "2024-07-25"), "Mut4": ("SRR37101565", "mut", "2024-07-25"),
    "Ctrl3": ("SRR37101573", "ctrl", "2024-07-25"), "Ctrl4": ("SRR37101572", "ctrl", "2024-07-25"),
    "Mut5": ("SRR37101564", "mut", "2025-05-14"), "Mut6": ("SRR37101563", "mut", "2025-05-14"),
    "Ctrl5": ("SRR37101570", "ctrl", "2025-05-14"), "Ctrl6": ("SRR37101569", "ctrl", "2025-05-14"),
}
HOX = {"HoxA": ("chr6", 52_100_000, 52_300_000), "HoxB": ("chr11", 96_200_000, 96_400_000),
       "HoxC": ("chr15", 102_900_000, 103_100_000), "HoxD": ("chr2", 74_600_000, 74_800_000)}
QUIET_CLASSES = {"q01": (0, 1), "q0": (0,)}
LOCAL = {"local250": 5000, "local1000": 20000}  # radius in bins
LOCAL_GAP = 100          # bins (5 kb) excluded on each side of the region itself
MIN_LOCAL_QUIET = 400    # bins (20 kb) of quiet chromatin required in the surround
REFS = ["q01", "q0", "local250", "local1000"]
NULL_SPACE = {"q01": "q01", "q0": "q0", "local250": "q01", "local1000": "q01"}
TAILS = [0.05, 0.10, 0.20]
LN2 = np.log(2)


def log(*a):
    print(*a, file=sys.stderr, flush=True)


def read_bed(path):
    df = pd.read_csv(path, sep="\t", header=None, comment="#", dtype={0: str}, usecols=[0, 1, 2])
    df.columns = ["chrom", "start", "end"]
    return df


def merge(df):
    out = {}
    for c, g in df.groupby("chrom"):
        g = g.sort_values("start")
        s, e = g.start.to_numpy(np.int64), g.end.to_numpy(np.int64)
        ms, me = [s[0]], [e[0]]
        for a, b in zip(s[1:], e[1:]):
            if a <= me[-1]:
                me[-1] = max(me[-1], b)
            else:
                ms.append(a)
                me.append(b)
        out[c] = (np.array(ms), np.array(me))
    return out


def overlaps(chrom, s, e, merged):
    res = np.zeros(len(s), dtype=bool)
    s, e, chrom = np.asarray(s), np.asarray(e), np.asarray(chrom)
    for c in np.unique(chrom):
        if c not in merged:
            continue
        ms, me = merged[c]
        i = np.flatnonzero(chrom == c)
        j = np.searchsorted(ms, e[i], side="left") - 1
        res[i] = (j >= 0) & (me[np.maximum(j, 0)] > s[i])
    return res


# ---------------------------------------------------------------- genome-wide arrays
class Genome:
    def __init__(self):
        z = np.load(LABELS)
        self.nb = {c: z[f"lab_{c}"].size for c in CHROMS}
        self.off, o = {}, 0
        for c in CHROMS:
            self.off[c] = o
            o += self.nb[c]
        self.n = o
        self.lab = np.concatenate([z[f"lab_{c}"] for c in CHROMS])
        self.rf = np.concatenate([z[f"rf_{c}"] for c in CHROMS])
        self.readable = self.lab != 7
        self.chrom_idx = np.repeat(np.arange(len(CHROMS), dtype=np.int8), [self.nb[c] for c in CHROMS])
        self.cstart = np.array([self.off[c] for c in CHROMS], dtype=np.int64)
        self.cend = self.cstart + np.array([self.nb[c] for c in CHROMS], dtype=np.int64)
        self.excl = np.zeros(self.n, dtype=bool)
        for p in (CRE, BLACKLIST):
            for c, s0, e0 in read_bed(p).itertuples(index=False):
                if c in self.off:
                    self.excl[self.off[c] + s0 // BIN: self.off[c] + (e0 - 1) // BIN + 1] = True
        self.lib = {}
        for name, (srr, g, d) in LIBS.items():
            b = np.load(BINDIR / f"{srr}.npz")
            self.lib[name] = np.concatenate([b[c] for c in CHROMS]).astype(np.int32)
        self.lib_readable = {k: int(v[self.readable].sum()) for k, v in self.lib.items()}
        self.pool = {}
        for d in DATES:
            for g in ("mut", "ctrl"):
                arr = np.zeros(self.n, dtype=np.int32)
                for name, (srr, gg, dd) in LIBS.items():
                    if gg == g and dd == d:
                        arr += self.lib[name]
                arr[~self.readable] = 0
                self.pool[(g, d)] = arr
        self.N = {k: int(v.sum()) for k, v in self.pool.items()}
        self.Nm = np.array([self.N[("mut", d)] for d in DATES], dtype=float)
        self.Nc = np.array([self.N[("ctrl", d)] for d in DATES], dtype=float)
        self.p = 1.0 / ((self.Nm + self.Nc) / 2)
        self.cs = {k: np.concatenate([[0], np.cumsum(v, dtype=np.int64)]) for k, v in self.pool.items()}
        # float64 accumulation (a float32 cumsum near 1e9 has ~64 bp resolution; bug in run 2)
        self.cs_rbp = np.concatenate([[0.0], np.cumsum(np.where(self.readable, self.rf.astype(np.float64) * BIN, 0.0))])
        self.q, self.q_incl = {}, {}
        for ref, cls in QUIET_CLASSES.items():
            m = np.isin(self.lab, cls)
            self.q_incl[ref] = self._lr(m)
            self.q[ref] = self._lr(m & ~self.excl)
        qm = np.isin(self.lab, QUIET_CLASSES["q01"]) & ~self.excl
        self.cs_quiet = {k: np.concatenate([[0], np.cumsum(np.where(qm, v, 0), dtype=np.int64)]) for k, v in self.pool.items()}
        self.cs_qbin = np.concatenate([[0], np.cumsum(qm, dtype=np.int64)])

    def _lr(self, m):
        return np.array([np.log2((self.pool[("mut", d)][m].sum() / self.N[("mut", d)]) /
                                 (self.pool[("ctrl", d)][m].sum() / self.N[("ctrl", d)])) for d in DATES])

    def bins(self, chrom, s, e):
        o = np.array([self.off[c] for c in chrom], dtype=np.int64)
        return o + np.asarray(s, np.int64) // BIN, o + (np.asarray(e, np.int64) - 1) // BIN + 1

    def counts(self, b0, b1):
        M = np.stack([self.cs[("mut", d)][b1] - self.cs[("mut", d)][b0] for d in DATES], 1)
        C = np.stack([self.cs[("ctrl", d)][b1] - self.cs[("ctrl", d)][b0] for d in DATES], 1)
        return M, C, self.cs_rbp[b1] - self.cs_rbp[b0]

    def offsets(self, b0, b1):
        """Per-region, per-date reference offsets for all REFS, and local quiet bins per local ref."""
        n = len(b0)
        out = {r: np.broadcast_to(self.q[r], (n, 4)).copy() for r in QUIET_CLASSES}
        qbins = {}
        ci = self.chrom_idx[np.minimum(b0, self.n - 1)]
        cs_, ce_ = self.cstart[ci], self.cend[ci]
        for ref, R in LOCAL.items():
            lo_o, hi_o = np.maximum(cs_, b0 - R), np.minimum(ce_, b1 + R)
            lo_i, hi_i = np.maximum(cs_, b0 - LOCAL_GAP), np.minimum(ce_, b1 + LOCAL_GAP)

            def ring(a):
                return (a[hi_o] - a[lo_o]) - (a[hi_i] - a[lo_i])
            mloc = np.stack([ring(self.cs_quiet[("mut", d)]) for d in DATES], 1).astype(float)
            cloc = np.stack([ring(self.cs_quiet[("ctrl", d)]) for d in DATES], 1).astype(float)
            qb = ring(self.cs_qbin)
            lr = np.log2(((mloc + 0.5) / self.Nm) / ((cloc + 0.5) / self.Nc))
            lr[qb < MIN_LOCAL_QUIET] = np.nan
            out[ref], qbins[ref] = lr, qb
        return out, qbins


def attach(G, df, b0, b1):
    """Add counts, offsets and T to a region table (in place); returns readable bp."""
    M, C, rbp = G.counts(b0, b1)
    for i, d in enumerate(DATES):
        df[f"m_{d}"], df[f"c_{d}"] = M[:, i], C[:, i]
    O, qb = G.offsets(b0, b1)
    for ref in REFS:
        for i, d in enumerate(DATES):
            df[f"off_{ref}_{d}"] = O[ref][:, i]
    for ref in LOCAL:
        df[f"localq_bins_{ref}"] = qb[ref]
    df["T"] = (1e7 * np.concatenate([M / G.Nm, C / G.Nc], 1)).mean(1)
    return rbp


def peak_universe(G, beds, cre, black, label):
    df = pd.concat(beds, ignore_index=True)
    n0 = len(df)
    df = df[df.chrom.isin(CHROMS)].reset_index(drop=True)
    log(label, "intervals", n0, "autosomal", len(df))
    b0, b1 = G.bins(df.chrom.to_numpy(), df.start, df.end)
    df["b0"], df["b1"] = b0, b1
    df["readable_bp"] = attach(G, df, b0, b1)
    df["cre"] = overlaps(df.chrom, df.start, df.end, cre)
    df["blacklist"] = overlaps(df.chrom, df.start, df.end, black)
    df["hox"] = ""
    for h, (c, s, e) in HOX.items():
        df.loc[(df.chrom == c) & (df.end > s) & (df.start < e), "hox"] = h
    return df


def quiet_space(G, space):
    q = np.isin(G.lab, QUIET_CLASSES[space]) & ~G.excl
    runmask = q | ((G.lab == 7) & ~G.excl)
    start_flag = runmask & np.concatenate([[True], ~runmask[:-1] | (G.chrom_idx[1:] != G.chrom_idx[:-1])])
    run_id = np.cumsum(start_flag) - 1
    qidx = np.flatnonzero(q)
    rid = run_id[qidx]
    change = np.flatnonzero(np.diff(rid)) + 1
    starts = np.concatenate([[0], change])
    ends = np.concatenate([change, [len(qidx)]]) - 1
    last = np.repeat(ends, ends - starts + 1)
    d_end = last - np.arange(len(qidx)) + 1
    csq = {k: np.concatenate([[0], np.cumsum(v[qidx], dtype=np.int64)]) for k, v in G.pool.items()}
    return dict(qidx=qidx, d_end=d_end, csq=csq, n_runs=len(starts))


def place_windows(Q, L, seed, label):
    """One non-overlapping window of L[i] quiet bins per target, uniform over valid free starts."""
    rng = np.random.default_rng(seed)
    nq = len(Q["qidx"])
    occ = np.zeros(nq + 1, dtype=bool)
    start = np.full(len(L), -1, dtype=np.int64)
    fails = 0
    for i in np.argsort(-L, kind="stable"):
        li = int(L[i])
        placed = False
        for _ in range(200):
            cand = rng.integers(0, nq, size=4096)
            cand = cand[Q["d_end"][cand] >= li]
            for j in cand[:64]:
                if not occ[j:j + li].any():
                    occ[j:j + li] = True
                    start[i] = j
                    placed = True
                    break
            if placed:
                break
        fails += not placed
    log(label, "placed", int((start >= 0).sum()), "of", len(L), "unplaced", fails)
    return start


def null_table(G, Q, readable_bp, peak_ids, k, seed, label):
    L = np.maximum(1, np.rint(np.asarray(readable_bp) * k / BIN)).astype(np.int64)
    st = place_windows(Q, L, seed, label)
    ok = st >= 0
    j0, j1 = st[ok], st[ok] + L[ok]
    g0, g1 = Q["qidx"][j0], Q["qidx"][j1 - 1] + 1  # global bin span of the window (half-open)
    chrom = np.array(CHROMS)[G.chrom_idx[g0]]
    offs_ = np.array([G.off[c] for c in chrom])
    nt = pd.DataFrame({"peak": np.asarray(peak_ids)[ok], "chrom": chrom, "start": (g0 - offs_) * BIN,
                       "end": (g1 - offs_) * BIN, "quiet_bins": L[ok], "readable_bp": L[ok] * BIN})
    # counts over the window's quiet bins only (compressed coordinates); offsets from the genomic span
    for i, d in enumerate(DATES):
        nt[f"m_{d}"] = Q["csq"][("mut", d)][j1] - Q["csq"][("mut", d)][j0]
        nt[f"c_{d}"] = Q["csq"][("ctrl", d)][j1] - Q["csq"][("ctrl", d)][j0]
    O, qb = G.offsets(g0, g1)
    for ref in REFS:
        for i, d in enumerate(DATES):
            nt[f"off_{ref}_{d}"] = O[ref][:, i]
    for ref in LOCAL:
        nt[f"localq_bins_{ref}"] = qb[ref]
    M, C = mc(nt)
    nt["T"] = (1e7 * np.concatenate([M / G.Nm, C / G.Nc], 1)).mean(1)
    nt["cre"] = False
    return nt


def binomial_table(G, peaks, ref, seed):
    """Resample mutant counts from each region's per-date total at the zero-excess mutant fraction."""
    rng = np.random.default_rng(seed)
    M, C = mc(peaks)
    O = offs(peaks, ref)
    n = (M + C).astype(np.int64)
    pi = G.Nm * 2.0 ** O / (G.Nm * 2.0 ** O + G.Nc)
    ok = ~np.isnan(pi).any(1)
    Ms = np.zeros_like(n)
    Ms[ok] = rng.binomial(n[ok], pi[ok])
    nt = peaks[["chrom", "start", "end", "cre", "T", "readable_bp"]].copy()
    nt["peak"] = np.arange(len(peaks))
    for i, d in enumerate(DATES):
        nt[f"m_{d}"], nt[f"c_{d}"] = Ms[:, i], n[:, i] - Ms[:, i]
        nt[f"off_{ref}_{d}"] = O[:, i]
    return nt[ok].reset_index(drop=True)


# ---------------------------------------------------------------- statistics
def mc(t):
    return (t[[f"m_{d}" for d in DATES]].to_numpy(float), t[[f"c_{d}" for d in DATES]].to_numpy(float))


def offs(t, ref):
    return t[[f"off_{ref}_{d}" for d in DATES]].to_numpy(float)


def excess(G, M, C, O):
    return np.log2((M / G.Nm + G.p) / (C / G.Nc + G.p)) - O


def set_excess(G, M, C, O, w, d):
    sm = (w * M[:, d]).sum()
    se = (w * C[:, d] * (G.Nm[d] / G.Nc[d]) * 2.0 ** O[:, d]).sum()
    return np.log2(sm / se) if sm > 0 and se > 0 else np.nan


def wquantile(x, w, q):
    o = np.argsort(x, kind="stable")
    cw = np.cumsum(w[o])
    return x[o][min(np.searchsorted(cw, q * cw[-1]), len(x) - 1)]


def strata_weights(Tp, Tn, nstrata=10):
    edges = np.quantile(Tp, np.linspace(0, 1, nstrata + 1))
    edges[0], edges[-1] = -np.inf, np.inf
    sp = np.searchsorted(edges, Tp, side="right") - 1
    sn = np.searchsorted(edges, Tn, side="right") - 1
    fp = np.bincount(sp, minlength=nstrata) / len(Tp)
    fn = np.bincount(sn, minlength=nstrata) / max(len(Tn), 1)
    w = np.where(fn[sn] > 0, fp[sn] / np.where(fn[sn] > 0, fn[sn], 1), 0.0)
    return w, sp, sn


def splits():
    for sel in itertools.combinations(range(4), 2):
        yield sel, tuple(d for d in range(4) if d not in sel)


def selection_stat(E, M, C, sel, rank):
    S = E[:, list(sel)].mean(1)
    if rank == "z":
        var = (1 / LN2 ** 2) * (1 / (M + 1) + 1 / (C + 1))
        S = S / (0.5 * np.sqrt(var[:, list(sel)].sum(1)))
    return S


def heldout(G, t, w, ref, rank, tag, tails=TAILS, member=None):
    """Select tails on two dates, measure the set excess on the other two; all 6 splits."""
    M, C = mc(t)
    O = offs(t, ref)
    E = excess(G, M, C, O)
    rows = []
    for sel, held in splits():
        S = selection_stat(E, M, C, sel, rank)
        H = E[:, list(held)].mean(1)
        o = np.argsort(S, kind="stable")
        cw = np.cumsum(w[o])
        for tail in tails:
            for direction in ("loss", "gain"):
                qq = tail if direction == "loss" else 1 - tail
                thr = S[o][min(np.searchsorted(cw, qq * cw[-1]), len(S) - 1)]
                s = S <= thr if direction == "loss" else S >= thr
                ws = w[s]
                he = [set_excess(G, M[s], C[s], O[s], ws, d) for d in held]
                r = dict(tag, ref=ref, rank=rank, sel="+".join(DATES[i] for i in sel),
                         held="+".join(DATES[i] for i in held), tail=tail, direction=direction,
                         n_selected=int(s.sum()), frac_selected=float(ws.sum() / w.sum()),
                         ctrl_frag_share_held=float((ws[:, None] * C[s][:, list(held)]).sum() /
                                                    (w[:, None] * C[:, list(held)]).sum()),
                         insample_set_excess=float(np.mean([set_excess(G, M[s], C[s], O[s], ws, d) for d in sel])),
                         held_date1=DATES[held[0]], held_date2=DATES[held[1]],
                         held_excess_date1=he[0], held_excess_date2=he[1], held_set_excess=float(np.mean(he)),
                         held_median_excess=float(wquantile(H[s], ws, 0.5)))
                if member is not None:
                    r["n_in_set"] = int((s & member).sum())
                    r["precision_vs_set"] = float((s & member).sum() / s.sum())
                    r["recall_of_set"] = float((s & member).sum() / member.sum())
                rows.append(r)
    return rows


def crosspair_cov(G, t, w, ref):
    M, C = mc(t)
    E = excess(G, M, C, offs(t, ref))
    out = []
    wa = w / w.sum()
    for A in [(0, 1), (0, 2), (0, 3)]:
        B = tuple(d for d in range(4) if d not in A)
        a, b = E[:, list(A)].mean(1), E[:, list(B)].mean(1)
        ma, mb = (wa * a).sum(), (wa * b).sum()
        cov = (wa * (a - ma) * (b - mb)).sum()
        va, vb = (wa * (a - ma) ** 2).sum(), (wa * (b - mb) ** 2).sum()
        out.append(dict(pairA="+".join(DATES[i] for i in A), pairB="+".join(DATES[i] for i in B),
                        cov=cov, var_A=va, var_B=vb, corr=cov / np.sqrt(va * vb), mean_A=ma, mean_B=mb))
    return out


def band(G, P, N, wn, ref, tag):
    """Replicated departures beyond a band: null 5th (95th) percentile in BOTH the selection pair and the
    held-out pair, thresholds computed within the peaks' T deciles. Null rates use the same rule."""
    Mp, Cp = mc(P)
    Mn, Cn = mc(N)
    Op, On = offs(P, ref), offs(N, ref)
    Ep, En = excess(G, Mp, Cp, Op), excess(G, Mn, Cn, On)
    _, sp, sn = strata_weights(P["T"].to_numpy(), N["T"].to_numpy())
    cp_all, cn_all = Cp.sum(1), Cn.sum(1)
    rows = []
    for sel, held in splits():
        Sp, Hp = Ep[:, list(sel)].mean(1), Ep[:, list(held)].mean(1)
        Sn, Hn = En[:, list(sel)].mean(1), En[:, list(held)].mean(1)
        callp = {k: np.zeros(len(Sp), bool) for k in ("loss", "gain")}
        calln = {k: np.zeros(len(Sn), bool) for k in ("loss", "gain")}
        skipped = 0
        for k in np.unique(sp):
            ip, inn = sp == k, sn == k
            if inn.sum() < 50:
                skipped += int(ip.sum())
                continue
            for direction, (qa, cmp) in {"loss": (0.05, np.less), "gain": (0.95, np.greater)}.items():
                ts, th = np.quantile(Sn[inn], qa), np.quantile(Hn[inn], qa)
                callp[direction][ip] = cmp(Sp[ip], ts) & cmp(Hp[ip], th)
                calln[direction][inn] = cmp(Sn[inn], ts) & cmp(Hn[inn], th)
        for direction in ("loss", "gain"):
            cp, cn = callp[direction], calln[direction]
            r = dict(tag, ref=ref, sel="+".join(DATES[i] for i in sel), held="+".join(DATES[i] for i in held),
                     direction=direction, n_peaks=len(cp), n_peaks_unclassifiable=skipped, n_called=int(cp.sum()),
                     frac_peaks=cp.mean(), null_frac=float((wn * cn).sum() / wn.sum()),
                     ctrl_frag_frac=float(cp_all[cp].sum() / cp_all.sum()),
                     null_ctrl_frag_frac=float((wn * cn_all)[cn].sum() / (wn * cn_all).sum()),
                     held_set_excess_called=float(np.mean([set_excess(G, Mp[cp], Cp[cp], Op[cp], np.ones(cp.sum()), d)
                                                           for d in held])) if cp.sum() else np.nan)
            r["net_frac_peaks"] = r["frac_peaks"] - r["null_frac"]
            r["net_ctrl_frag_frac"] = r["ctrl_frag_frac"] - r["null_ctrl_frag_frac"]
            rows.append(r)
    return rows


def density_strata(G, P, nulls, ref, tag, nstrata=10):
    """Held-out set excess by decile of control density measured on the selection dates only."""
    rows = []
    for sel, held in splits():
        sets = {}
        for name, (t, w) in ({"peaks": (P, np.ones(len(P)))} | nulls).items():
            M, C = mc(t)
            dens = (C[:, list(sel)].sum(1) / G.Nc[list(sel)].sum()) / (t.readable_bp.to_numpy() / 1000)
            sets[name] = (t, w, M, C, offs(t, ref), dens)
        edges = np.quantile(sets["peaks"][5], np.linspace(0, 1, nstrata + 1))
        edges[0], edges[-1] = -np.inf, np.inf
        cp_held = sets["peaks"][3][:, list(held)].sum()
        for name, (t, w, M, C, O, dens) in sets.items():
            st = np.searchsorted(edges, dens, side="right") - 1
            for k in range(nstrata):
                m = st == k
                if m.sum() < 20:
                    rows.append(dict(tag, ref=ref, set=name, decile=k, sel="+".join(DATES[i] for i in sel), n=int(m.sum())))
                    continue
                he = [set_excess(G, M[m], C[m], O[m], w[m], d) for d in held]
                rows.append(dict(tag, ref=ref, set=name, decile=k, sel="+".join(DATES[i] for i in sel), n=int(m.sum()),
                                 dens_lo=edges[k], dens_hi=edges[k + 1], held_set_excess=float(np.mean(he)),
                                 insample_set_excess=float(np.mean([set_excess(G, M[m], C[m], O[m], w[m], d) for d in sel])),
                                 ctrl_frag_share_held=float(C[m][:, list(held)].sum() / cp_held) if name == "peaks" else np.nan))
    return rows


# ---------------------------------------------------------------- Hox and composition
def hox_tables(G, me3_merged):
    lib_rows, date_rows = [], []
    for h, (c, s, e) in HOX.items():
        b0, b1 = G.off[c] + s // BIN, G.off[c] + (e - 1) // BIN + 1
        idx = np.arange(b0, b1)
        pos = (idx - G.off[c]) * BIN
        inpk = overlaps(np.array([c] * len(idx)), pos, pos + BIN, me3_merged)
        rd = G.readable[idx]
        O, qb = G.offsets(np.array([b0]), np.array([b1]))
        for sname, m in {"me3_peak_bins": inpk & rd, "whole_interval": rd}.items():
            rbp = float((G.rf[idx] * BIN)[m].sum())
            for name, (srr, g, d) in LIBS.items():
                n = int(G.lib[name][idx][m].sum())
                lib_rows.append(dict(cluster=h, region=sname, readable_bp=rbp, library=name, genotype=g, date=d,
                                     count=n, readable_total=G.lib_readable[name], share=n / G.lib_readable[name]))
            for i, d in enumerate(DATES):
                mm = int(G.pool[("mut", d)][idx][m].sum())
                cc = int(G.pool[("ctrl", d)][idx][m].sum())
                lr = np.log2((mm / G.Nm[i]) / (cc / G.Nc[i]))
                r = dict(cluster=h, region=sname, readable_bp=rbp, date=d, mut_count=mm, ctrl_count=cc,
                         log2_share_ratio=lr)
                for ref in REFS:
                    r[f"excess_{ref}"] = lr - O[ref][0, i]
                for ref in LOCAL:
                    r[f"localq_bins_{ref}"] = int(qb[ref][0])
                date_rows.append(r)
    return pd.DataFrame(lib_rows), pd.DataFrame(date_rows)


def composition(G, sets):
    rows = []
    names = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only"]
    ctrl_all = sum(G.pool[("ctrl", d)].astype(np.int64) for d in DATES)
    mut_all = sum(G.pool[("mut", d)].astype(np.int64) for d in DATES)
    for sname, df in sets.items():
        mask = np.zeros(G.n + 1, dtype=np.int32)
        b0, b1 = G.bins(df.chrom.to_numpy(), df.start, df.end)
        np.add.at(mask, b0, 1)
        np.add.at(mask, b1, -1)
        m = (np.cumsum(mask[:-1]) > 0) & G.readable
        lab = G.lab[m]
        cc = np.bincount(lab, weights=ctrl_all[m], minlength=8)
        mmc = np.bincount(lab, weights=mut_all[m], minlength=8)
        bp = np.bincount(lab, minlength=8) * BIN
        for i, nm in enumerate(names):
            rows.append(dict(set=sname, n_intervals=len(df), cls=nm, readable_bp_bins=int(bp[i]),
                             frac_territory=bp[i] / bp[:7].sum(), ctrl_frags=int(cc[i]),
                             frac_ctrl_frags=cc[i] / cc[:7].sum(), mut_frags=int(mmc[i]),
                             frac_mut_frags=mmc[i] / mmc[:7].sum()))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- main
def build(G, a, out):
    cre, black = merge(read_bed(CRE)), merge(read_bed(BLACKLIST))
    active = merge(pd.concat([read_bed(EPI / f"{k}_ctrl.bed") for k in ("K27ac", "K4me3", "ATAC")]))
    me3_bed = read_bed(EPI / "K27me3_ctrl.bed")
    me3 = peak_universe(G, [me3_bed.assign(set="me3")], cre, black, "K27me3_ctrl")
    me3["active_overlap"] = overlaps(me3.chrom, me3.start, me3.end, active)
    sets = {k: read_bed(PI / f"K119ub_fullpeak_{k}.bed") for k in ("up", "down", "invariant")}
    ub = peak_universe(G, [v.assign(set=k) for k, v in sets.items()], cre, black, "K119ub_consensus")
    ub["active_overlap"] = overlaps(ub.chrom, ub.start, ub.end, active)
    ov = {}
    for a1, a2 in itertools.combinations(sets, 2):
        s1 = sets[a1][sets[a1].chrom.isin(CHROMS)]
        ov[f"{a1}_overlapping_{a2}"] = int(overlaps(s1.chrom, s1.start, s1.end, merge(sets[a2][sets[a2].chrom.isin(CHROMS)])).sum())
    for U in (me3, ub):
        M, C = mc(U)
        for ref in REFS:
            E = excess(G, M, C, offs(U, ref))
            for i, d in enumerate(DATES):
                U[f"excess_{ref}_{d}"] = E[:, i]
    me3.to_csv(out / "peaks_me3.tsv.gz", sep="\t", index=False)
    ub.to_csv(out / "peaks_ubconsensus.tsv.gz", sep="\t", index=False)
    meta = {"pooled_readable": {f"{g}_{d}": v for (g, d), v in G.N.items()},
            "quiet_shift_excl_cre_blacklist": {k: v.tolist() for k, v in G.q.items()},
            "quiet_shift_incl": {k: v.tolist() for k, v in G.q_incl.items()},
            "diffbind_overlaps": ov, "local": {"radius_bins": LOCAL, "gap_bins": LOCAL_GAP, "min_quiet_bins": MIN_LOCAL_QUIET}}
    nulls = {}
    allc = sum(G.pool[k].astype(np.int64) for k in G.pool)
    for uname, U in [("me3", me3), ("ub", ub)]:
        for space in QUIET_CLASSES:
            Q = quiet_space(G, space)
            qmask = np.isin(G.lab, QUIET_CLASSES[space]) & ~G.excl
            dens_q = allc[qmask].sum() / (G.rf[qmask] * BIN).sum()
            M, C = mc(U)
            k = (M.sum() + C.sum()) / U.readable_bp.sum() / dens_q
            meta[f"k_{uname}_{space}"], meta[f"quiet_runs_{space}"] = k, Q["n_runs"]
            log(uname, space, "density ratio k =", round(k, 3))
            rng = np.random.default_rng(11 + (50 if uname == "ub" else 0))
            # ub consensus (~117 Mb x k) cannot be placed without overlap in one draw: partition its peaks.
            part = rng.permutation(len(U)) % a.draws if uname == "ub" else None
            prim = []
            for draw in range(a.draws):
                ids = np.flatnonzero(part == draw) if part is not None else np.arange(len(U))
                nt = null_table(G, Q, U.readable_bp.to_numpy()[ids], ids, k,
                                seed=1000 * draw + (7 if space == "q0" else 3) + (50 if uname == "ub" else 0),
                                label=f"{uname}/{space}/primary{draw}")
                nt["draw"] = draw
                prim.append(nt)
            nulls[(uname, space, "primary")] = pd.concat(prim, ignore_index=True)
            nt = null_table(G, Q, U.readable_bp.to_numpy(), np.arange(len(U)), 1.0,
                            seed=99 + (50 if uname == "ub" else 0) + (7 if space == "q0" else 0),
                            label=f"{uname}/{space}/samewidth")
            nt["draw"] = 0
            nulls[(uname, space, "samewidth")] = nt
            del Q
    for key, nt in nulls.items():
        nt.to_csv(SCRATCH / f"null_v2_{'_'.join(key)}.tsv.gz", sep="\t", index=False)
    json.dump(meta, open(out / "run_meta.json", "w"), indent=1, default=float)
    hl, hd = hox_tables(G, merge(me3_bed))
    hl.to_csv(out / "hox_library_shares.tsv", sep="\t", index=False)
    hd.to_csv(out / "hox_by_date.tsv", sep="\t", index=False)
    comp = composition(G, {k: v[v.chrom.isin(CHROMS)] for k, v in sets.items()})
    comp.to_csv(out / "diffbind_composition.tsv", sep="\t", index=False)
    return me3, ub, nulls


def analyse(G, a, out, me3, ub, nulls):
    tail_rows, band_rows, cov_rows, filt_rows, dens_rows = [], [], [], [], []
    plan = [("me3", me3, {"me3_all": np.ones(len(me3), bool), "me3_no_active": ~me3.active_overlap.to_numpy(),
                          "me3_with_active": me3.active_overlap.to_numpy()}, ["cre_excluded"]),
            ("ub", ub, {"ub_consensus": np.ones(len(ub), bool), "ub_down_literal": (ub.set == "down").to_numpy()},
             ["cre_excluded", "cre_included"])]
    for uname, U, subsets, cre_modes in plan:
        binom = {ref: pd.concat([binomial_table(G, U, ref, seed=5000 + r + 50 * (uname == "ub") + 7 * i)
                                 .assign(draw=r) for r in range(a.binom)], ignore_index=True)
                 for i, ref in enumerate(REFS)}
        for tmin in a.tmin:
            for cre_mode in cre_modes:
                for sname, smask in subsets.items():
                    base = smask & (U["T"].to_numpy() >= tmin)
                    if cre_mode == "cre_excluded":
                        base &= ~U.cre.to_numpy()
                    for ref in REFS:
                        keep = base & ~np.isnan(offs(U, ref)).any(1)
                        P = U[keep].reset_index(drop=True)
                        pid = np.flatnonzero(keep)
                        filt_rows.append(dict(universe=uname, subset=sname, tmin=tmin, cre=cre_mode, ref=ref,
                                              n_subset=int(smask.sum()), n_pass=len(P),
                                              ctrl_frags_subset=int(mc(U[smask])[1].sum()), ctrl_frags_pass=int(mc(P)[1].sum())))
                        tag = dict(universe=uname, subset=sname, tmin=tmin, cre=cre_mode, null="peaks", weighting="none")
                        for rank in ("raw", "z"):
                            tail_rows += heldout(G, P, np.ones(len(P)), ref, rank, tag)
                        cov_rows += [dict(tag, ref=ref, **r) for r in crosspair_cov(G, P, np.ones(len(P)), ref)]
                        nd = {}
                        for kind in ("primary", "samewidth", "binomial"):
                            nt = binom[ref] if kind == "binomial" else nulls[(uname, NULL_SPACE[ref], kind)]
                            N = nt[nt.peak.isin(pid) & (nt["T"] >= tmin)]
                            N = N[~np.isnan(offs(N, ref)).any(1)].reset_index(drop=True)
                            if len(N) < 200:
                                log("skip null", uname, sname, kind, ref, tmin, cre_mode, len(N))
                                continue
                            wsets = {"unweighted": np.ones(len(N))}
                            if kind == "primary":
                                wsets["Tmatched"] = strata_weights(P["T"].to_numpy(), N["T"].to_numpy())[0]
                            for wname, wn in wsets.items():
                                t2 = dict(tag, null=kind, weighting=wname)
                                for rank in ("raw", "z"):
                                    tail_rows += heldout(G, N, wn, ref, rank, t2)
                                cov_rows += [dict(t2, ref=ref, **r) for r in crosspair_cov(G, N, wn, ref)]
                            wb = wsets.get("Tmatched", wsets["unweighted"])
                            band_rows += band(G, P, N, wb, ref, dict(universe=uname, subset=sname, tmin=tmin,
                                                                      cre=cre_mode, band=kind))
                            if kind in ("primary", "samewidth"):
                                nd[kind] = (N, np.ones(len(N)))
                        if tmin == a.tmin[0] and cre_mode == "cre_excluded":
                            dens_rows += density_strata(G, P, nd, ref, dict(universe=uname, subset=sname, tmin=tmin))
                    log("done", uname, sname, tmin, cre_mode)
    pd.DataFrame(filt_rows).to_csv(out / "filters.tsv", sep="\t", index=False)
    pd.DataFrame(tail_rows).to_csv(out / "heldout_tails.tsv.gz", sep="\t", index=False)
    pd.DataFrame(band_rows).to_csv(out / "band_calls.tsv.gz", sep="\t", index=False)
    pd.DataFrame(cov_rows).to_csv(out / "crosspair_cov.tsv.gz", sep="\t", index=False)
    pd.DataFrame(dens_rows).to_csv(out / "density_strata.tsv.gz", sep="\t", index=False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="/data2/codex/research/investigations/ub_composition/specific/results")
    ap.add_argument("--draws", type=int, default=3)
    ap.add_argument("--binom", type=int, default=5)
    ap.add_argument("--tmin", type=float, nargs="+", default=[10.0, 25.0])
    ap.add_argument("--reuse", action="store_true", help="reload peak and null tables written by a previous build")
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    G = Genome()
    log("pooled readable totals", G.N)
    log("quiet shifts (excl Cre+blacklist)", {k: v.round(5).tolist() for k, v in G.q.items()},
        "incl", {k: v.round(5).tolist() for k, v in G.q_incl.items()})
    pd.DataFrame({"date": DATES, "N_mut": G.Nm, "N_ctrl": G.Nc, "pseudocount_share": G.p,
                  **{f"{r}_shift": G.q[r] for r in QUIET_CLASSES},
                  **{f"{r}_shift_incl_cre_blacklist": G.q_incl[r] for r in QUIET_CLASSES}}
                 ).to_csv(out / "date_shifts.tsv", sep="\t", index=False)
    if a.reuse:
        me3 = pd.read_csv(out / "peaks_me3.tsv.gz", sep="\t")
        ub = pd.read_csv(out / "peaks_ubconsensus.tsv.gz", sep="\t")
        nulls = {(u, sp, k): pd.read_csv(SCRATCH / f"null_v2_{u}_{sp}_{k}.tsv.gz", sep="\t")
                 for u in ("me3", "ub") for sp in QUIET_CLASSES for k in ("primary", "samewidth")}
        log("reused tables from", out, "and", SCRATCH)
    else:
        me3, ub, nulls = build(G, a, out)
    analyse(G, a, out, me3, ub, nulls)
    log("finished")


if __name__ == "__main__":
    main()
