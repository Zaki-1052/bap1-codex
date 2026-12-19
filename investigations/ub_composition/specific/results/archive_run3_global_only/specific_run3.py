# research/investigations/ub_composition/specific/code/specific.py
"""Size specific H2AK119ub losses (and gains) at control H3K27me3 domains beyond the genome-wide
"block" shift of quiet chromatin, using held-out collection dates.

Units and definitions
- Fragments: unique MAPQ>=30 autosomal fragments, assigned to 50 bp bins by midpoint (cached by
  cache_bins.py; reproduces ../../results/counts_H2AK119ubLate.tsv exactly).
- Readable bins: label class 0-6 in labels_50bp.npz (class 7 = <50% readable in the lab's hard-masked
  mm10 or an assembly gap). Every region count uses readable bins only; denominators are each
  library's readable fragment total.
- Regions are taken at bin resolution like composition.py paint(): [start, end) -> bins
  start//50 .. (end-1)//50.
- Counts are pooled within genotype within collection date (4 dates; 1v1, 1v1, 2v2, 2v2).
- Per-region, per-date excess:  e_d = log2((m/Nm + p)/(c/Nc + p)) - q_d
    m, c   pooled mutant / control counts in the region on date d
    Nm, Nc pooled readable fragment totals on date d
    p      pseudocount in share units, one fragment at the mean pooled depth of the date
    q_d    pooled log2 mutant/control share of the quiet reference (classes 0+1, or 0 only)
- Set-level (held-out) excess: log2(sum m / Nm) / (sum c / Nc)) - q_d over the selected set,
  no pseudocount; averaged with equal weight over the two held-out dates.
- Selection uses only the two selection dates. Filters and count strata use a genotype-symmetric,
  depth-normalised total over all dates (T = mean over the 8 genotype-date pools of 1e7*count/N).
Null models
- primary: quiet windows of L quiet bins inside one run of quiet-or-unreadable bins (no peak or
  flank bins), L = readable bp of the matched peak * k / 50, k = (all-library fragment density in
  the universe) / (density in the quiet reference). Several non-overlapping draws, fixed seeds.
  Reweighted to the peaks' distribution of T deciles.
- secondary: same construction with k = 1 (same readable width, lower counts).
- binomial: each peak's own per-date totals resampled with mutant fraction implied by zero excess.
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
REFS = {"q01": (0, 1), "q0": (0,)}
TAILS = [0.05, 0.10, 0.20]
LN2 = np.log(2)


def log(*a):
    print(*a, file=sys.stderr, flush=True)


# ---------------------------------------------------------------- genome-wide arrays
class Genome:
    def __init__(self):
        z = np.load(LABELS)
        self.nb = {c: z[f"lab_{c}"].size for c in CHROMS}
        self.off = {}
        o = 0
        for c in CHROMS:
            self.off[c] = o
            o += self.nb[c]
        self.n = o
        self.lab = np.concatenate([z[f"lab_{c}"] for c in CHROMS])
        self.rf = np.concatenate([z[f"rf_{c}"] for c in CHROMS])
        self.readable = self.lab != 7
        # chromosome of each global bin (for run breaks and coordinates)
        self.chrom_idx = np.repeat(np.arange(len(CHROMS), dtype=np.int8), [self.nb[c] for c in CHROMS])
        # per-library counts and genotype-date pools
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
        self.cs = {k: np.concatenate([[0], np.cumsum(v, dtype=np.int64)]) for k, v in self.pool.items()}
        # float64 accumulation: a float32 cumsum near 1e9 has ~64 bp resolution (bug in run 2)
        self.cs_rbp = np.concatenate([[0.0], np.cumsum(np.where(self.readable, self.rf.astype(np.float64) * BIN, 0.0), dtype=np.float64)])
        self.cs_rbin = np.concatenate([[0], np.cumsum(self.readable, dtype=np.int64)])
        # Math1-Cre artifact bins: the lab's control consensus peaks already subtract these regions,
        # so they are painted as quiet. Exclude them from the quiet reference and null placement.
        self.cre_bin = np.zeros(self.n, dtype=bool)
        for c, s0, e0 in read_bed(CRE)[["chrom", "start", "end"]].itertuples(index=False):
            self.cre_bin[self.off[c] + s0 // BIN: self.off[c] + (e0 - 1) // BIN + 1] = True
        self.q, self.q_with_cre = {}, {}
        for ref, cls in REFS.items():
            m = np.isin(self.lab, cls)
            self.q_with_cre[ref] = np.array([np.log2((self.pool[("mut", d)][m].sum() / self.N[("mut", d)]) /
                                                     (self.pool[("ctrl", d)][m].sum() / self.N[("ctrl", d)])) for d in DATES])
            m &= ~self.cre_bin
            self.q[ref] = np.array([np.log2((self.pool[("mut", d)][m].sum() / self.N[("mut", d)]) /
                                            (self.pool[("ctrl", d)][m].sum() / self.N[("ctrl", d)])) for d in DATES])
        self.Nm = np.array([self.N[("mut", d)] for d in DATES], dtype=float)
        self.Nc = np.array([self.N[("ctrl", d)] for d in DATES], dtype=float)
        self.p = 1.0 / ((self.Nm + self.Nc) / 2)

    def bins(self, chrom, s, e):
        o = np.array([self.off[c] for c in chrom], dtype=np.int64)
        return o + np.asarray(s, np.int64) // BIN, o + (np.asarray(e, np.int64) - 1) // BIN + 1

    def region_counts(self, b0, b1):
        M = np.stack([self.cs[("mut", d)][b1] - self.cs[("mut", d)][b0] for d in DATES], 1)
        C = np.stack([self.cs[("ctrl", d)][b1] - self.cs[("ctrl", d)][b0] for d in DATES], 1)
        rbp = self.cs_rbp[b1] - self.cs_rbp[b0]
        rbin = self.cs_rbin[b1] - self.cs_rbin[b0]
        return M, C, rbp, rbin


def read_bed(path, extra=False):
    df = pd.read_csv(path, sep="\t", header=None, comment="#", dtype={0: str})
    df = df.iloc[:, :4] if extra and df.shape[1] >= 4 else df.iloc[:, :3]
    df.columns = ["chrom", "start", "end"] + (["name"] if df.shape[1] == 4 else [])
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
    s, e = np.asarray(s), np.asarray(e)
    chrom = np.asarray(chrom)
    for c in np.unique(chrom):
        if c not in merged:
            continue
        ms, me = merged[c]
        i = np.flatnonzero(chrom == c)
        j = np.searchsorted(ms, e[i], side="left") - 1
        res[i] = (j >= 0) & (me[np.maximum(j, 0)] > s[i])
    return res


# ---------------------------------------------------------------- tables
def T_stat(G, M, C):
    """Genotype-symmetric, depth-normalised abundance: mean over 8 pools of fragments per 1e7."""
    return (1e7 * np.concatenate([M / G.Nm, C / G.Nc], 1)).mean(1)


def peak_universe(G, beds, cre, label):
    df = pd.concat(beds, ignore_index=True)
    n0 = len(df)
    df = df[df.chrom.isin(CHROMS)].reset_index(drop=True)
    log(label, "intervals", n0, "autosomal", len(df))
    b0, b1 = G.bins(df.chrom.to_numpy(), df.start, df.end)
    M, C, rbp, rbin = G.region_counts(b0, b1)
    df["b0"], df["b1"], df["readable_bp"], df["readable_bins"] = b0, b1, rbp, rbin
    for i, d in enumerate(DATES):
        df[f"m_{d}"], df[f"c_{d}"] = M[:, i], C[:, i]
    df["T"] = T_stat(G, M, C)
    df["cre"] = overlaps(df.chrom, df.start, df.end, cre)
    df["hox"] = ""
    for h, (c, s, e) in HOX.items():
        df.loc[(df.chrom == c) & (df.end > s) & (df.start < e), "hox"] = h
    return df


def quiet_space(G, ref):
    """Compressed quiet-bin coordinates: runs of quiet-or-unreadable bins, broken at chromosome ends."""
    cls = REFS[ref]
    q = np.isin(G.lab, cls) & ~G.cre_bin
    runmask = q | ((G.lab == 7) & ~G.cre_bin)
    # run boundaries: a new run starts where runmask turns on or a chromosome starts
    start_flag = runmask & np.concatenate([[True], ~runmask[:-1] | (G.chrom_idx[1:] != G.chrom_idx[:-1])])
    run_id = np.cumsum(start_flag) - 1
    qidx = np.flatnonzero(q)
    rid = run_id[qidx]
    # number of quiet bins from each quiet bin to the end of its run (compressed space)
    last = np.empty(len(qidx), dtype=np.int64)
    change = np.flatnonzero(np.diff(rid)) + 1
    ends = np.concatenate([change, [len(qidx)]]) - 1
    starts = np.concatenate([[0], change])
    lens = ends - starts + 1
    last = np.repeat(ends, lens)
    d_end = last - np.arange(len(qidx)) + 1
    csq = {k: np.concatenate([[0], np.cumsum(v[qidx], dtype=np.int64)]) for k, v in G.pool.items()}
    return dict(qidx=qidx, d_end=d_end, csq=csq, n_runs=len(starts))


def place_windows(Q, L, seed, label):
    """Place one non-overlapping window of L[i] quiet bins per target, uniform over valid starts."""
    rng = np.random.default_rng(seed)
    nq = len(Q["qidx"])
    occ = np.zeros(nq + 1, dtype=bool)
    start = np.full(len(L), -1, dtype=np.int64)
    order = np.argsort(-L, kind="stable")
    fails = 0
    for i in order:
        li = int(L[i])
        placed = False
        for attempt in range(200):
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
        if not placed:
            fails += 1
    log(label, "placed", int((start >= 0).sum()), "of", len(L), "unplaced", fails)
    return start


def null_table(G, Q, readable_bp, peak_ids, k, seed, label, cre):
    L = np.maximum(1, np.rint(np.asarray(readable_bp) * k / BIN)).astype(np.int64)
    st = place_windows(Q, L, seed, label)
    ok = st >= 0
    j0, j1 = st[ok], st[ok] + L[ok]
    M = np.stack([Q["csq"][("mut", d)][j1] - Q["csq"][("mut", d)][j0] for d in DATES], 1)
    C = np.stack([Q["csq"][("ctrl", d)][j1] - Q["csq"][("ctrl", d)][j0] for d in DATES], 1)
    g0, g1 = Q["qidx"][j0], Q["qidx"][j1 - 1]
    ci = G.chrom_idx[g0]
    chrom = np.array(CHROMS)[ci]
    offs = np.array([G.off[c] for c in chrom])
    s_bp, e_bp = (g0 - offs) * BIN, (g1 - offs + 1) * BIN
    nt = pd.DataFrame({"peak": np.asarray(peak_ids)[ok], "chrom": chrom, "start": s_bp, "end": e_bp,
                       "quiet_bins": L[ok]})
    for i, d in enumerate(DATES):
        nt[f"m_{d}"], nt[f"c_{d}"] = M[:, i], C[:, i]
    nt["T"] = T_stat(G, M, C)
    nt["cre"] = overlaps(nt.chrom, nt.start, nt.end, cre)
    return nt


def binomial_table(G, peaks, ref, seed):
    rng = np.random.default_rng(seed)
    M, C = mc(peaks)
    n = (M + C).astype(np.int64)
    q = G.q[ref]
    pi = G.Nm * 2.0 ** q / (G.Nm * 2.0 ** q + G.Nc)
    Ms = rng.binomial(n, np.broadcast_to(pi, n.shape))
    nt = peaks[["chrom", "start", "end", "cre"]].copy()
    nt["peak"] = np.arange(len(peaks))
    for i, d in enumerate(DATES):
        nt[f"m_{d}"], nt[f"c_{d}"] = Ms[:, i], n[:, i] - Ms[:, i]
    nt["T"] = peaks["T"].to_numpy()
    return nt


# ---------------------------------------------------------------- statistics
def mc(t):
    return (t[[f"m_{d}" for d in DATES]].to_numpy(float), t[[f"c_{d}" for d in DATES]].to_numpy(float))


def excess(G, M, C, ref):
    return np.log2((M / G.Nm + G.p) / (C / G.Nc + G.p)) - G.q[ref]


def wquantile(x, w, q):
    o = np.argsort(x, kind="stable")
    cw = np.cumsum(w[o])
    return x[o][min(np.searchsorted(cw, q * cw[-1]), len(x) - 1)]


def wmedian(x, w):
    return wquantile(x, w, 0.5) if len(x) else np.nan


def set_excess(G, M, C, w, d, ref):
    sm, sc = (w * M[:, d]).sum(), (w * C[:, d]).sum()
    if sm <= 0 or sc <= 0:
        return np.nan
    return np.log2((sm / G.Nm[d]) / (sc / G.Nc[d])) - G.q[ref][d]


def strata_weights(Tp, Tn, nstrata=10):
    edges = np.quantile(Tp, np.linspace(0, 1, nstrata + 1))
    edges[0], edges[-1] = -np.inf, np.inf
    sp = np.searchsorted(edges, Tp, side="right") - 1
    sn = np.searchsorted(edges, Tn, side="right") - 1
    fp = np.bincount(sp, minlength=nstrata) / len(Tp)
    fn = np.bincount(sn, minlength=nstrata) / max(len(Tn), 1)
    w = np.where(fn[sn] > 0, fp[sn] / np.where(fn[sn] > 0, fn[sn], 1), 0.0)
    return w, sp, sn, edges


def splits():
    for sel in itertools.combinations(range(4), 2):
        yield sel, tuple(d for d in range(4) if d not in sel)


def selection_stat(E, M, C, sel, rank):
    S = E[:, list(sel)].mean(1)
    if rank == "z":
        var = (1 / LN2 ** 2) * (1 / (M + 1) + 1 / (C + 1))
        S = S / (0.5 * np.sqrt(var[:, list(sel)].sum(1)))
    return S


def heldout(G, t, w, ref, rank, tag):
    """Select tails on two dates, measure pooled excess on the other two; all 6 splits."""
    M, C = mc(t)
    E = excess(G, M, C, ref)
    rows = []
    ctot = (w[:, None] * C).sum(0)
    for sel, held in splits():
        S = selection_stat(E, M, C, sel, rank)
        H = E[:, list(held)].mean(1)
        o = np.argsort(S, kind="stable")
        cw = np.cumsum(w[o])
        for tail in TAILS:
            for direction in ("loss", "gain"):
                qq = tail if direction == "loss" else 1 - tail
                thr = S[o][min(np.searchsorted(cw, qq * cw[-1]), len(S) - 1)]
                s = S <= thr if direction == "loss" else S >= thr
                ws = w[s]
                r = dict(tag, ref=ref, rank=rank, sel="+".join(DATES[i] for i in sel),
                         held="+".join(DATES[i] for i in held), tail=tail, direction=direction,
                         n_selected=int(s.sum()), w_selected=float(ws.sum()), frac_selected=float(ws.sum() / w.sum()),
                         ctrl_frag_share_held=float((ws[:, None] * C[s][:, list(held)]).sum() / ctot[list(held)].sum()),
                         ctrl_frag_share_all=float((ws[:, None] * C[s]).sum() / ctot.sum()))
                r["insample_set_excess"] = float(np.mean([set_excess(G, M[s], C[s], ws, d, ref) for d in sel]))
                he = [set_excess(G, M[s], C[s], ws, d, ref) for d in held]
                r["held_date1"], r["held_date2"] = DATES[held[0]], DATES[held[1]]
                r["held_excess_date1"], r["held_excess_date2"] = he
                r["held_set_excess"] = float(np.mean(he))
                r["held_median_peak_excess"] = float(wmedian(H[s], ws))
                rows.append(r)
    return rows


def crosspair_cov(G, t, w, ref):
    M, C = mc(t)
    E = excess(G, M, C, ref)
    out = []
    for A in [(0, 1), (0, 2), (0, 3)]:
        B = tuple(d for d in range(4) if d not in A)
        a, b = E[:, list(A)].mean(1), E[:, list(B)].mean(1)
        wa = w / w.sum()
        ma, mb = (wa * a).sum(), (wa * b).sum()
        cov = (wa * (a - ma) * (b - mb)).sum()
        va, vb = (wa * (a - ma) ** 2).sum(), (wa * (b - mb) ** 2).sum()
        out.append(dict(pairA="+".join(DATES[i] for i in A), pairB="+".join(DATES[i] for i in B),
                        cov=cov, var_A=va, var_B=vb, corr=cov / np.sqrt(va * vb), mean_A=ma, mean_B=mb))
    return out


def band(G, peaks, nulls, wn, ref, tag):
    """Replicated loss/gain beyond the count-stratified quiet band (null 5th/95th pct in both halves)."""
    Mp, Cp = mc(peaks)
    Mn, Cn = mc(nulls)
    Ep, En = excess(G, Mp, Cp, ref), excess(G, Mn, Cn, ref)
    _, sp, sn, _ = strata_weights(peaks["T"].to_numpy(), nulls["T"].to_numpy())
    cp_all = Cp.sum(1)
    cn_all = Cn.sum(1)
    rows = []
    for sel, held in splits():
        Sp, Hp = Ep[:, list(sel)].mean(1), Ep[:, list(held)].mean(1)
        Sn, Hn = En[:, list(sel)].mean(1), En[:, list(held)].mean(1)
        callp = {"loss": np.zeros(len(Sp), bool), "gain": np.zeros(len(Sp), bool)}
        calln = {"loss": np.zeros(len(Sn), bool), "gain": np.zeros(len(Sn), bool)}
        for k in np.unique(sp):
            ip, inn = sp == k, sn == k
            if inn.sum() < 50:
                continue
            for direction, (qa, cmp) in {"loss": (0.05, np.less), "gain": (0.95, np.greater)}.items():
                ts, th = np.quantile(Sn[inn], qa), np.quantile(Hn[inn], qa)
                callp[direction][ip] = cmp(Sp[ip], ts) & cmp(Hp[ip], th)
                calln[direction][inn] = cmp(Sn[inn], ts) & cmp(Hn[inn], th)
        for direction in ("loss", "gain"):
            cp, cn = callp[direction], calln[direction]
            r = dict(tag, ref=ref, sel="+".join(DATES[i] for i in sel), held="+".join(DATES[i] for i in held),
                     direction=direction, n_peaks=len(cp), n_called=int(cp.sum()), frac_peaks=cp.mean(),
                     null_frac_windows=float((wn * cn).sum() / wn.sum()),
                     ctrl_frag_frac=float(cp_all[cp].sum() / cp_all.sum()),
                     null_ctrl_frag_frac=float((wn * cn_all)[cn].sum() / (wn * cn_all).sum()),
                     held_set_excess_called=float(np.mean([set_excess(G, Mp[cp], Cp[cp], np.ones(cp.sum()), d, ref)
                                                           for d in held])) if cp.sum() else np.nan)
            r["net_frac_peaks"] = r["frac_peaks"] - r["null_frac_windows"]
            r["net_ctrl_frag_frac"] = r["ctrl_frag_frac"] - r["null_ctrl_frag_frac"]
            rows.append(r)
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
        sets = {"me3_peak_bins": inpk & rd, "whole_interval": rd}
        for sname, m in sets.items():
            rbp = float((G.rf[idx] * BIN)[m].sum())
            for name, (srr, g, d) in LIBS.items():
                n = int(G.lib[name][idx][m].sum())
                lib_rows.append(dict(cluster=h, region=sname, readable_bp=rbp, library=name, genotype=g, date=d,
                                     count=n, readable_total=G.lib_readable[name], share=n / G.lib_readable[name]))
            for i, d in enumerate(DATES):
                mm = int(G.pool[("mut", d)][idx][m].sum())
                cc = int(G.pool[("ctrl", d)][idx][m].sum())
                lr = np.log2((mm / G.Nm[i]) / (cc / G.Nc[i]))
                date_rows.append(dict(cluster=h, region=sname, readable_bp=rbp, date=d, mut_count=mm, ctrl_count=cc,
                                      log2_share_ratio=lr, excess_q01=lr - G.q["q01"][i], excess_q0=lr - G.q["q0"][i]))
    return pd.DataFrame(lib_rows), pd.DataFrame(date_rows)


def composition(G, sets):
    rows = []
    names = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only"]
    ctrl_all = sum(G.pool[("ctrl", d)] for d in DATES)
    mut_all = sum(G.pool[("mut", d)] for d in DATES)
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
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="/data2/codex/research/investigations/ub_composition/specific/results")
    ap.add_argument("--draws", type=int, default=3)
    ap.add_argument("--binom", type=int, default=10)
    ap.add_argument("--tmin", type=float, nargs="+", default=[10.0, 5.0, 25.0])
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    G = Genome()
    log("pooled readable totals", G.N)
    log("quiet shifts", {k: v.round(5).tolist() for k, v in G.q.items()})
    pd.DataFrame({"date": DATES, "N_mut": G.Nm, "N_ctrl": G.Nc, "pseudocount_share": G.p,
                  "q01_shift": G.q["q01"], "q0_shift": G.q["q0"],
                  "q01_shift_incl_cre": G.q_with_cre["q01"], "q0_shift_incl_cre": G.q_with_cre["q0"]}).to_csv(out / "date_shifts.tsv", sep="\t", index=False)

    cre = merge(read_bed(CRE))
    active = merge(pd.concat([read_bed(EPI / f"{k}_ctrl.bed") for k in ("K27ac", "K4me3", "ATAC")]))
    me3_bed = read_bed(EPI / "K27me3_ctrl.bed")
    me3_merged = merge(me3_bed)

    # universes
    me3 = peak_universe(G, [me3_bed.assign(set="me3")], cre, "K27me3_ctrl")
    me3["active_overlap"] = overlaps(me3.chrom, me3.start, me3.end, active)
    sets = {k: read_bed(PI / f"K119ub_fullpeak_{k}.bed") for k in ("up", "down", "invariant")}
    for k, v in sets.items():
        log("DiffBind", k, len(v), "autosomal", int(v.chrom.isin(CHROMS).sum()))
    ub = peak_universe(G, [v.assign(set=k) for k, v in sets.items()], cre, "K119ub_consensus")
    ub["active_overlap"] = overlaps(ub.chrom, ub.start, ub.end, active)
    # overlaps between DiffBind sets
    ov = {}
    for a1, a2 in itertools.combinations(sets, 2):
        s2 = merge(sets[a2][sets[a2].chrom.isin(CHROMS)])
        s1 = sets[a1][sets[a1].chrom.isin(CHROMS)]
        ov[f"{a1}_overlapping_{a2}"] = int(overlaps(s1.chrom, s1.start, s1.end, s2).sum())
    log("DiffBind set overlaps", ov)
    for U in (me3, ub):
        Mu, Cu = mc(U)
        for ref in REFS:
            Eu = excess(G, Mu, Cu, ref)
            for i, d in enumerate(DATES):
                U[f"excess_{ref}_{d}"] = Eu[:, i]
    me3.to_csv(out / "peaks_me3.tsv.gz", sep="\t", index=False)
    ub.to_csv(out / "peaks_ubconsensus.tsv.gz", sep="\t", index=False)

    # density ratios (all libraries, genotype-symmetric) and null windows
    meta = {"pooled_readable": {f"{g}_{d}": v for (g, d), v in G.N.items()}, "quiet_shift": {k: v.tolist() for k, v in G.q.items()},
            "diffbind_overlaps": ov}
    nulls = {}
    for uname, U in [("me3", me3), ("ub", ub)]:
        for ref in REFS:
            Q = quiet_space(G, ref)
            qmask = np.isin(G.lab, REFS[ref]) & ~G.cre_bin
            allc = sum(G.pool[k] for k in G.pool)
            dens_q = allc[qmask].sum() / (G.rf[qmask] * BIN).sum()
            Mu, Cu = mc(U)
            dens_u = (Mu.sum() + Cu.sum()) / U.readable_bp.sum()
            k = dens_u / dens_q
            meta[f"k_{uname}_{ref}"] = k
            meta[f"quiet_runs_{ref}"] = Q["n_runs"]
            log(uname, ref, "density ratio k =", round(k, 3))
            rng = np.random.default_rng(11 + (50 if uname == "ub" else 0))
            # me3: every draw matches every peak; ub consensus (~117 Mb x k) cannot be placed without overlap,
            # so its peaks are partitioned at random across the draws (one window per peak overall).
            part = rng.permutation(len(U)) % a.draws if uname == "ub" else None
            prim = []
            for draw in range(a.draws):
                ids = np.flatnonzero(part == draw) if part is not None else np.arange(len(U))
                nt = null_table(G, Q, U.readable_bp.to_numpy()[ids], ids, k,
                                seed=1000 * draw + (7 if ref == "q0" else 3) + (50 if uname == "ub" else 0),
                                label=f"{uname}/{ref}/primary{draw}", cre=cre)
                nt["draw"] = draw
                prim.append(nt)
            nulls[(uname, ref, "primary")] = pd.concat(prim, ignore_index=True)
            nt = null_table(G, Q, U.readable_bp.to_numpy(), np.arange(len(U)), 1.0,
                            seed=99 + (50 if uname == "ub" else 0) + (7 if ref == "q0" else 0),
                            label=f"{uname}/{ref}/samewidth", cre=cre)
            nt["draw"] = 0
            nulls[(uname, ref, "samewidth")] = nt
            bl = []
            for r in range(a.binom):
                nt = binomial_table(G, U, ref, seed=5000 + r + (50 if uname == "ub" else 0) + (7 if ref == "q0" else 0))
                nt["draw"] = r
                bl.append(nt)
            nulls[(uname, ref, "binomial")] = pd.concat(bl, ignore_index=True)
            del Q
    for key, nt in nulls.items():
        if key[2] != "binomial":
            nt.to_csv(SCRATCH / f"null_{'_'.join(map(str, key))}.tsv.gz", sep="\t", index=False)
    json.dump(meta, open(out / "run_meta.json", "w"), indent=1, default=float)

    # analyses
    tail_rows, band_rows, cov_rows, filt_rows = [], [], [], []
    me3_subsets = {"me3_all": np.ones(len(me3), bool), "me3_no_active": ~me3.active_overlap.to_numpy(),
                   "me3_with_active": me3.active_overlap.to_numpy()}
    ub_subsets = {"ub_consensus": np.ones(len(ub), bool), "ub_down_literal": (ub.set == "down").to_numpy()}
    for uname, U, subsets in [("me3", me3, me3_subsets), ("ub", ub, ub_subsets)]:
        for tmin in a.tmin:
            for cre_mode in ("cre_excluded", "cre_included"):
                for sname, smask in subsets.items():
                    keep = smask & (U["T"].to_numpy() >= tmin)
                    if cre_mode == "cre_excluded":
                        keep &= ~U.cre.to_numpy()
                    P = U[keep].reset_index(drop=True)
                    pid = np.flatnonzero(keep)
                    filt_rows.append(dict(universe=uname, subset=sname, tmin=tmin, cre=cre_mode, n_peaks_subset=int(smask.sum()),
                                          n_pass=len(P), ctrl_frags_subset=int(mc(U[smask])[1].sum()),
                                          ctrl_frags_pass=int(mc(P)[1].sum())))
                    for ref in REFS:
                        tag = dict(universe=uname, subset=sname, tmin=tmin, cre=cre_mode, null="peaks", draw="-")
                        wp = np.ones(len(P))
                        for rank in ("raw", "z"):
                            tail_rows += heldout(G, P, wp, ref, rank, tag)
                        cov_rows += [dict(tag, ref=ref, **r) for r in crosspair_cov(G, P, wp, ref)]
                        for (un, rf, kind), nt in nulls.items():
                            if un != uname or rf != ref:
                                continue
                            N = nt[nt.peak.isin(pid) & (nt["T"] >= tmin)]
                            if cre_mode == "cre_excluded":
                                N = N[~N.cre]
                            N = N.reset_index(drop=True)
                            if len(N) < 200:
                                log("skip null", uname, sname, kind, ref, tmin, cre_mode, "n", len(N))
                                continue
                            groups = {"pooled": N}
                            if kind == "primary" and uname == "me3" and tmin == a.tmin[0] and cre_mode == "cre_excluded":
                                groups |= {f"draw{d}": N[N.draw == d].reset_index(drop=True) for d in sorted(N.draw.unique())}
                            for gname, NN in groups.items():
                                ntag = dict(universe=uname, subset=sname, tmin=tmin, cre=cre_mode, null=kind, draw=gname)
                                wsets = {"unweighted": np.ones(len(NN))}
                                if kind == "primary":
                                    wsets["Tmatched"] = strata_weights(P["T"].to_numpy(), NN["T"].to_numpy())[0]
                                for wname, wn in wsets.items():
                                    t2 = dict(ntag, weighting=wname)
                                    for rank in ("raw", "z"):
                                        tail_rows += heldout(G, NN, wn, ref, rank, t2)
                                    cov_rows += [dict(t2, ref=ref, **r) for r in crosspair_cov(G, NN, wn, ref)]
                                if kind == "primary":
                                    band_rows += band(G, P, NN, wsets["Tmatched"], ref,
                                                      dict(universe=uname, subset=sname, tmin=tmin, cre=cre_mode, draw=gname))
                    log("done", uname, sname, tmin, cre_mode)
    pd.DataFrame(filt_rows).to_csv(out / "filters.tsv", sep="\t", index=False)
    T = pd.DataFrame(tail_rows)
    T["weighting"] = T["weighting"].fillna("none")
    T.to_csv(out / "heldout_tails.tsv.gz", sep="\t", index=False)
    pd.DataFrame(band_rows).to_csv(out / "band_calls.tsv", sep="\t", index=False)
    Cv = pd.DataFrame(cov_rows)
    Cv["weighting"] = Cv.get("weighting", pd.Series(dtype=str)).fillna("none")
    Cv.to_csv(out / "crosspair_cov.tsv", sep="\t", index=False)

    hl, hd = hox_tables(G, me3_merged)
    hl.to_csv(out / "hox_library_shares.tsv", sep="\t", index=False)
    hd.to_csv(out / "hox_by_date.tsv", sep="\t", index=False)
    comp = composition(G, {k: v[v.chrom.isin(CHROMS)] for k, v in sets.items()} |
                       {"down_cre_excluded": sets["down"][sets["down"].chrom.isin(CHROMS)
                                                          & ~overlaps(sets["down"].chrom, sets["down"].start, sets["down"].end, cre)]})
    comp.to_csv(out / "diffbind_composition.tsv", sep="\t", index=False)
    log("finished")


if __name__ == "__main__":
    main()
