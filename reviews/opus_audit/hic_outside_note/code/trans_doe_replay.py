# research/reviews/opus_audit/hic_outside_note/code/trans_doe_replay.py
"""Fig 7C / S9D-F trans contact change, re-implemented without cooler/cooltools, then re-run on edge sets
re-derived with a normalized FitHiC2 bias (fithic_bias_recompute.py) and on age- or genotype-neutral selections.

Lab definition (Figure7_ring1b/scripts/trans_dOE_dPC1_panels.py):
  edge = FitHiC2 inter-chromosomal call (q < 1e-3) with both 100 kb bins in the trans_v2 anchor set; autosomes;
         Cre-artifact mask on either fragment midpoint; pairs de-duplicated as unordered 100 kb bin pairs.
  O/E  = mean over the 3x3 window of balanced/expected_trans(chromA, chromB) at 100 kb (NaN weights ignored,
         absent pixels = 0; NaN if the window leaves the chromosome).
  dev  : dOE = log2(adult ctrl O/E / P13 ctrl O/E); dPC1 = mean of the two anchors' (adult - P13) ctrl HOMER PC1.
  geno : dOE = log2(mut / ctrl) within an age.
Usage: python trans_doe_replay.py <fithic_results_dir> <outdir>
"""
import sys
import time

import h5py
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

FDIR, OUT = sys.argv[1], sys.argv[2]
R, W, QCUT = 100_000, 1, 1e-3
AUTOS = [f"chr{i}" for i in range(1, 20)]
HC = "/data2/rs_256/hic/cool"
COOL = {f"{tp}_{g}": f"{HC}/cooltools/mark_saddle/{tp}/data/coolers/{g}_100kb.cool"
        for tp in ("P13", "adult") for g in ("ctrl", "mut")}
PCF = {"P13": f"{HC}/paper/reference/homer/P13_compartments.txt",
       "adult": f"{HC}/paper/reference/homer/adult_compartments.txt"}
T2 = f"{HC}/paper/Figure7_ring1b/results/trans_v2"
LAB = f"{HC}/paper/Figure7_ring1b/results"
MASK = [("chr6", 64725000, 64735000), ("chr8", 49660000, 49835000), ("chr8", 30000000, 43000000)]
t0 = time.time()


def log(m):
    print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)


def masked(c, p):
    return any(c == mc and ms <= p <= me for mc, ms, me in MASK)


def norm(pairs):
    out = set()
    for c1, m1, c2, m2 in pairs:
        if c1 not in AUTOS or c2 not in AUTOS or c1 == c2 or masked(c1, m1) or masked(c2, m2):
            continue
        out.add(tuple(sorted([(c1, int(m1) // R), (c2, int(m2) // R)])))
    return [(a[0], a[1], b[0], b[1]) for a, b in sorted(out)]


class Trans:
    """Streams a 100 kb cooler once: per-chromosome-pair expected and a lookup of balanced pixels."""

    def __init__(self, path, need_bins):
        with h5py.File(path, "r") as h:
            names = [x.decode() if isinstance(x, bytes) else x for x in h["chroms/name"][:]]
            self.chrom = np.array(names)[h["bins/chrom"][:]]
            self.start = h["bins/start"][:]
            self.w = h["bins/weight"][:].astype(float)
            self.off = {c: int(np.flatnonzero(self.chrom == c)[0]) for c in AUTOS}
            self.nb = {c: int((self.chrom == c).sum()) for c in AUTOS}
            ci = np.full(len(self.chrom), -1)
            for k, c in enumerate(AUTOS):
                ci[self.chrom == c] = k
            self.ci = ci
            valid = (ci >= 0) & np.isfinite(self.w)
            need = np.zeros(len(self.chrom), bool)
            for c, b in need_bins:
                for d in range(-W, W + 1):
                    if 0 <= b + d < self.nb[c]:
                        need[self.off[c] + b + d] = True
            nv = np.array([valid[ci == k].sum() for k in range(19)], float)
            tot = np.zeros((19, 19))
            n = h["pixels/bin1_id"].shape[0]
            self.keys, self.vals = [], []
            for lo in range(0, n, 20_000_000):
                b1 = h["pixels/bin1_id"][lo:lo + 20_000_000].astype(np.int64)
                b2 = h["pixels/bin2_id"][lo:lo + 20_000_000].astype(np.int64)
                ct = h["pixels/count"][lo:lo + 20_000_000].astype(float)
                ok = valid[b1] & valid[b2] & (ci[b1] != ci[b2])
                b1, b2, ct = b1[ok], b2[ok], ct[ok]
                bal = ct * self.w[b1] * self.w[b2]
                a, b = np.minimum(ci[b1], ci[b2]), np.maximum(ci[b1], ci[b2])
                tot += np.bincount(a * 19 + b, weights=bal, minlength=361).reshape(19, 19)
                keep = need[b1] & need[b2]
                self.keys.append(b1[keep] * len(self.chrom) + b2[keep]); self.vals.append(bal[keep])
            self.keys = np.concatenate(self.keys); self.vals = np.concatenate(self.vals)
            o = np.argsort(self.keys); self.keys = self.keys[o]; self.vals = self.vals[o]
            E = tot / np.outer(nv, nv)
            self.E = np.maximum(E, E.T)
            self.valid = valid

    def oe3(self, c1, b1, c2, b2):
        k1, k2 = AUTOS.index(c1), AUTOS.index(c2)
        ex = self.E[k1, k2]
        if b1 - W < 0 or b2 - W < 0 or b1 + W >= self.nb[c1] or b2 + W >= self.nb[c2]:
            return np.nan
        g1 = self.off[c1] + np.arange(b1 - W, b1 + W + 1)
        g2 = self.off[c2] + np.arange(b2 - W, b2 + W + 1)
        G1, G2 = np.meshgrid(g1, g2, indexing="ij")
        lo, hi = np.minimum(G1, G2).ravel(), np.maximum(G1, G2).ravel()
        v = np.zeros(lo.size)
        pos = np.searchsorted(self.keys, lo * len(self.chrom) + hi)
        hit = (pos < len(self.keys)) & (self.keys[np.minimum(pos, len(self.keys) - 1)] == lo * len(self.chrom) + hi)
        v[hit] = self.vals[pos[hit]]
        bad = ~(self.valid[lo] & self.valid[hi])
        v[bad] = np.nan
        if np.all(np.isnan(v)):
            return np.nan
        return np.nanmean(v / ex)


def pc1_100(path, grp):
    df = pd.read_csv(path, sep="\t")
    df = df.rename(columns={df.columns[1]: "c", df.columns[2]: "s"})
    cc = [c for c in df.columns if f"/{grp}_M" in c and "PC1.bedGraph" in c]
    # The P13 file's PeakID header holds the annotatePeaks command (which names the bedGraphs), so the lab's
    # string filter also picks PeakID; its values coerce to NaN and drop out of the mean. Replicate that, but
    # require exactly three numeric replicate columns.
    num = df[cc].apply(pd.to_numeric, errors="coerce")
    numeric_cols = [c for c in cc if num[c].notna().mean() > 0.5]
    assert len(numeric_cols) == 3, numeric_cols
    df["pc1"] = num.mean(axis=1)
    df = df[df.c.isin(AUTOS)].dropna(subset=["pc1"])
    df["b100"] = df.s.astype(int) // R
    g = df.groupby(["c", "b100"]).pc1.mean()
    return {(c, b): v for (c, b), v in g.items()}


def mpc(d, pairs):
    return np.array([np.nanmean([d.get((c1, b1), np.nan), d.get((c2, b2), np.nan)]) for c1, b1, c2, b2 in pairs])


def lab_edges(tp, cond):
    s = pd.read_csv(f"{T2}/{tp}/{cond}_100_sig_anchor_trans.csv")
    return [(r.chr1, int(r.fragmentMid1), r.chr2, int(r.fragmentMid2)) for r in s.itertuples()]


def my_edges(tp, cond, col, cut=QCUT):
    a = pd.read_csv(f"{FDIR}/anchor_pairs_{tp}_{cond}.tsv.gz", sep="\t")
    a = a[a[col] < cut]
    return [(r.chr1, int(r.mid1), r.chr2, int(r.mid2)) for r in a.itertuples()]


NEED = set()
for tp in ("adult", "P13"):
    an = pd.read_csv(f"{T2}/{tp}/anchors_100kb.bed", sep="\t", header=None)
    NEED |= {(c, int(s_) // R) for c, s_ in zip(an[0], an[1]) if c in AUTOS}
log(f"loading coolers; anchor bins needed {len(NEED)}")
T = {k: Trans(p, NEED) for k, p in COOL.items()}
log("coolers loaded")
PC = {f"{tp}_{g}": pc1_100(PCF[tp], g) for tp in ("P13", "adult") for g in ("ctrl", "mut")}


def evaluate(name, pairs, kind, tp=None):
    pairs = list(pairs)
    if kind == "dev":
        a = np.array([T["adult_ctrl"].oe3(*p) for p in pairs]); b = np.array([T["P13_ctrl"].oe3(*p) for p in pairs])
        dpc = mpc(PC["adult_ctrl"], pairs) - mpc(PC["P13_ctrl"], pairs)
        col = mpc(PC["adult_ctrl"], pairs)
    else:
        a = np.array([T[f"{tp}_mut"].oe3(*p) for p in pairs]); b = np.array([T[f"{tp}_ctrl"].oe3(*p) for p in pairs])
        dpc = mpc(PC[f"{tp}_mut"], pairs) - mpc(PC[f"{tp}_ctrl"], pairs)
        col = mpc(PC[f"{tp}_ctrl"], pairs)
    with np.errstate(divide="ignore", invalid="ignore"):
        d = np.log2(a / b)
    m = np.isfinite(d) & np.isfinite(dpc) & np.isfinite(col)
    rho, p = spearmanr(dpc[m], d[m]) if m.sum() > 2 else (np.nan, np.nan)
    row = dict(set=name, kind=kind, tp=tp or "dev", n_pairs=len(pairs), n_finite=int(m.sum()),
               median_dOE=float(np.median(d[m])) if m.any() else np.nan,
               frac_negative=float((d[m] < 0).mean()) if m.any() else np.nan, rho_dOE_dPC1=rho, p=p)
    log(f"{name}: {row}")
    return row, pd.DataFrame(dict(c1=[x[0] for x in pairs], b1=[x[1] for x in pairs], c2=[x[2] for x in pairs],
                                  b2=[x[3] for x in pairs], dPC1=dpc, dOE=d, colPC1=col))


rows = []
detail = {}
# 1) validation: lab sets
dev_lab = norm(lab_edges("adult", "ctrl") + lab_edges("P13", "ctrl"))
r, dd = evaluate("lab_dev_ctrl_union", dev_lab, "dev"); rows.append(r); detail["lab_dev"] = dd
ref = pd.read_csv(f"{LAB}/F7C_trans_dev.csv")
v = dict(n_ref=len(ref), n_mine=int(np.isfinite(dd.dOE).sum()),
         max_abs_diff_sorted_dOE=float(np.max(np.abs(np.sort(ref.dOE.to_numpy()) - np.sort(dd.dOE.dropna().to_numpy()))))
         if len(ref) == np.isfinite(dd.dOE).sum() else np.nan,
         max_abs_diff_sorted_dPC1=float(np.max(np.abs(np.sort(ref.dPC1.to_numpy()) - np.sort(dd.dPC1.dropna().to_numpy()))))
         if len(ref) == np.isfinite(dd.dPC1).sum() else np.nan)
log(f"validation vs F7C_trans_dev.csv: {v}")
pd.DataFrame([v]).to_csv(f"{OUT}/validation_F7C.tsv", sep="\t", index=False)
for tp in ("adult", "P13"):
    s = norm(lab_edges(tp, "ctrl") + lab_edges(tp, "mut"))
    r, dd = evaluate(f"lab_{tp}_geno_union", s, "geno", tp); rows.append(r); detail[f"lab_{tp}"] = dd
    ref = pd.read_csv(f"{LAB}/S9_trans_dOE_{'adultcko' if tp == 'adult' else 'P13cko'}.csv")
    ok = np.isfinite(dd.dOE) & np.isfinite(dd.dPC1) & np.isfinite(dd.colPC1)
    vd = float(np.max(np.abs(np.sort(ref.dOE.to_numpy()) - np.sort(dd.dOE[ok].to_numpy())))) if len(ref) == ok.sum() else np.nan
    log(f"validation vs S9 {tp}: n_ref {len(ref)} n_mine {int(ok.sum())} max sorted dOE diff {vd}")
    rows[-1]["validation_max_sorted_diff"] = vd

# 2) as-run edges re-derived by me (should equal lab sets) and corrected-bias edges
for scheme in ("q_file", "q_corr_all", "q_corr_inter"):
    ad = set(norm(my_edges("adult", "ctrl", scheme))); p13 = set(norm(my_edges("P13", "ctrl", scheme)))
    r, dd = evaluate(f"{scheme}_dev_ctrl_union", sorted(ad | p13), "dev"); rows.append(r); detail[f"{scheme}_dev"] = dd
    # selection diagnostics: called at one age only vs both ages
    for lab_, S in (("P13only", p13 - ad), ("adultonly", ad - p13), ("both", ad & p13)):
        r, _ = evaluate(f"{scheme}_dev_{lab_}", sorted(S), "dev"); rows.append(r)
    for tp in ("adult", "P13"):
        c = set(norm(my_edges(tp, "ctrl", scheme))); mu = set(norm(my_edges(tp, "mut", scheme)))
        r, dd = evaluate(f"{scheme}_{tp}_geno_union", sorted(c | mu), "geno", tp); rows.append(r)
        for lab_, S in (("ctrlonly", c - mu), ("mutonly", mu - c), ("both", c & mu)):
            r, _ = evaluate(f"{scheme}_{tp}_geno_{lab_}", sorted(S), "geno", tp); rows.append(r)
    # held-out selections (selection on other animals than those measured, so noise in the measured
    # libraries cannot drive selection): dev change in controls for edges called in mutants; genotype change
    # at one age for edges called (either genotype) at the other age.
    adm = set(norm(my_edges("adult", "mut", scheme))); p13m = set(norm(my_edges("P13", "mut", scheme)))
    r, _ = evaluate(f"{scheme}_dev_selected_in_mutants", sorted(adm | p13m), "dev"); rows.append(r)
    for tp, other in (("adult", "P13"), ("P13", "adult")):
        S = set(norm(my_edges(other, "ctrl", scheme))) | set(norm(my_edges(other, "mut", scheme)))
        r, _ = evaluate(f"{scheme}_{tp}_geno_selected_at_{other}", sorted(S), "geno", tp); rows.append(r)

# 3) Fig 7H: RING1B-anchored adult union, single-pixel O/E, lost (<0) vs gained (>0) by log2(cKO/ctrl)
RB = pd.read_csv(f"{HC}/paper/reference/peaks/consensus/Epi/adult_ctrl_Ring1B.bed", sep="\t", header=None).iloc[:, :3]
RB.columns = ["chrom", "start", "end"]
RBC = {c: s for c, s in RB[RB.chrom.isin(AUTOS)].groupby("chrom")}


def at_ring(c, mid, w=50000):
    s = RBC.get(c)
    return s is not None and bool(((s.start < mid + w) & (s.end > mid - w)).any())


def oe1(t, c1, m1, c2, m2):
    k1, k2 = AUTOS.index(c1), AUTOS.index(c2)
    g1, g2 = t.off[c1] + m1 // R, t.off[c2] + m2 // R
    lo, hi = min(g1, g2), max(g1, g2)
    if not (t.valid[lo] and t.valid[hi]):
        return np.nan
    key = lo * len(t.chrom) + hi
    pos = np.searchsorted(t.keys, key)
    v = t.vals[pos] if pos < len(t.keys) and t.keys[pos] == key else 0.0
    return v / t.E[k1, k2]


def ring_7h(name, raw_pairs):
    P = sorted({(c1, int(m1), c2, int(m2)) for c1, m1, c2, m2 in raw_pairs if c1 != c2})
    P = [p for p in P if at_ring(p[0], p[1]) and at_ring(p[2], p[3])]
    wt = np.array([oe1(T["adult_ctrl"], *p) for p in P]); ko = np.array([oe1(T["adult_mut"], *p) for p in P])
    ok = np.isfinite(wt) & np.isfinite(ko)
    lg = np.clip(np.log2(np.clip(ko[ok], 1e-3, None) / np.clip(wt[ok], 1e-3, None)), -2, 2)
    row = dict(set=name, n_ring_pairs=len(P), n_finite=int(ok.sum()), lost=int((lg < 0).sum()),
               gained=int((lg > 0).sum()), zero=int((lg == 0).sum()), median_log2=float(np.median(lg)) if ok.any() else np.nan)
    log(f"7H {name}: {row}")
    return row


def raw_edges(tp, cond, col):
    a = pd.read_csv(f"{FDIR}/anchor_pairs_{tp}_{cond}.tsv.gz", sep="\t")
    a = a[a[col] < QCUT]
    return list(zip(a.chr1, a.mid1, a.chr2, a.mid2))


h_rows = []
labu = pd.read_csv(f"{T2}/adult/union_100_sig_anchor_trans.csv")
h_rows.append(ring_7h("lab_union_file", zip(labu.chr1, labu.fragmentMid1, labu.chr2, labu.fragmentMid2)))
labh = pd.read_csv(f"{LAB}/ring1b_circos_edges.csv")
h_rows[-1].update(lab_reference_n=len(labh), lab_reference_lost=int((labh.log2 < 0).sum()),
                  lab_reference_gained=int((labh.log2 > 0).sum()))
for scheme in ("q_file", "q_corr_all"):
    h_rows.append(ring_7h(f"{scheme}_adult_union", raw_edges("adult", "ctrl", scheme) + raw_edges("adult", "mut", scheme)))
    h_rows.append(ring_7h(f"{scheme}_adult_ctrl_only_calls", raw_edges("adult", "ctrl", scheme)))
    h_rows.append(ring_7h(f"{scheme}_adult_mut_only_calls", raw_edges("adult", "mut", scheme)))
    h_rows.append(ring_7h(f"{scheme}_selected_at_P13", raw_edges("P13", "ctrl", scheme) + raw_edges("P13", "mut", scheme)))
pd.DataFrame(h_rows).to_csv(f"{OUT}/fig7h_ring_counts.tsv", sep="\t", index=False)

pd.DataFrame(rows).to_csv(f"{OUT}/trans_doe_summary.tsv", sep="\t", index=False)
for k, dd in detail.items():
    dd.to_csv(f"{OUT}/trans_doe_{k}.tsv.gz", sep="\t", index=False)
log("done")
