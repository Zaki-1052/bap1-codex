# research/reviews/opus_audit/norm_compare/code/methods.py
"""Assemble per-library scales a_l for every method, compute genotype offsets S per unit and class effects.

Methods computed here (R-side methods M3, M4, M7 are read from results/r_factors.tsv):
  M1   depth                      a = 0
  M2a  lab percentile, plotted tracks (adult)        a = log2(track total over readable bins)
  M2b  lab percentile rule on fragment coverage      a = log2 N - log2 p99
  M5   median of ratios (DESeq2 estimateSizeFactors formula) on readable 10 kb bins
  M6a  unmarked chromatin > 100 kb from any control peak: equal reads there  a = -log2(n_far / N)
  M6b  as M6a, also > 10 kb from any DiffBind-tested H2AK119ub full peak (adult)
  M8   background-shape bound: b_l = q-quantile over 100 kb windows of share_l / shape share;
       equal background reads b_l * N_l   ->  a = -log2 b_l.  Shapes: IgG1, IgG2 bigwigs (adult),
       per-genotype input library (ESC), uniform readable territory (both).
  M9a  invariant set, held out: 10 kb bins in the top quarter of control signal and lowest quarter of
       between-control SD on selection units, > 20 kb from the mark's DiffBind up/down peaks (adult);
       a = -log2(share of reads in the set), evaluated on held-out units
  M9b  invariant set, held out: bins whose selection-unit mutant/control log ratio is closest to the median
Usage: python methods.py [suffix]
"""
import itertools
import sys

import numpy as np
import pandas as pd
import pyBigWig

from config import BIN, CHROMS, IGG, MASKS, SCRATCH, UNIT

MAT = SCRATCH / "matrices"
RES = UNIT / "results"
CLASS_GROUPS = {
    "me3_only": ["me3_only"], "bivalent": ["bivalent"], "active": ["active"], "ub_other": ["ub_other"],
    "flank": ["flank"], "quiet_inter": ["quiet_inter"], "quiet_genic": ["quiet_genic"],
    "quiet": ["quiet_inter", "quiet_genic"],
}


def unit_offsets(a, lib):
    """S per unit = mean_mut(a) - mean_ctrl(a)."""
    d = lib.assign(a=a).groupby(["unit", "genotype"]).a.mean().unstack()
    d = d.dropna()
    return (d["mut"] - d["ctrl"]).rename("S")


def share_effects(lib):
    """Depth-scale (share) effect per class and unit: mean log2 share mut - ctrl."""
    rows = []
    groups = dict(CLASS_GROUPS)
    cols = {g: lib[[f"n_{c}" for c in cs]].sum(axis=1) for g, cs in groups.items()}
    if lib.system.iloc[0] == "adult":
        cols.update(ov_up=lib.n_ov_up, ov_down=lib.n_ov_down, ov_invariant=lib.n_ov_invariant)
    cols.update(hox=lib.n_hox, far100=lib.n_far100)
    for g, v in cols.items():
        l = np.log2(v / lib.N)
        d = lib.assign(l=l).groupby(["unit", "genotype"]).l.mean().unstack().dropna()
        for u, e in (d["mut"] - d["ctrl"]).items():
            rows.append(dict(cls=g, unit=u, share_effect=e))
    rows += [dict(cls="readable_total", unit=u, share_effect=0.0) for u in sorted(lib.unit.unique())
             if set(lib[lib.unit == u].genotype) == {"ctrl", "mut"}]
    return pd.DataFrame(rows)


def median_of_ratios(M):
    keep = (M > 0).all(axis=0)
    L = np.log(M[:, keep])
    lg = L.mean(axis=0)
    return np.exp(np.median(L - lg, axis=1)), int(keep.sum())


def windows_100k(bins1k, M1k, rf_min=0.5):
    """Aggregate readable 1 kb bins to 100 kb windows within chromosomes."""
    chrom = bins1k.chrom.to_numpy()
    w = np.empty(len(bins1k), dtype=np.int64)
    rows = []
    k = 0
    for c in CHROMS:
        idx = np.flatnonzero(chrom == c)
        w[idx] = k + np.arange(idx.size) // 100
        k += (idx.size + 99) // 100
    agg = np.vstack([np.bincount(w, weights=M1k[i], minlength=k) for i in range(M1k.shape[0])])
    rf = np.bincount(w, weights=bins1k.rf.to_numpy(), minlength=k) / np.bincount(w, minlength=k)
    return agg, rf, w, k


def igg_1k(path, bins1k, system):
    """IgG coverage (bp-weighted) summed over readable 50 bp bins, per 1 kb bin."""
    mk = np.load(MASKS / f"{system}.npz")
    bw = pyBigWig.open(str(path))
    out = []
    for c in CHROMS:
        rd = mk[f"readable_{c}"]
        n = rd.size
        v = np.zeros(n, dtype=np.float64)
        iv = bw.intervals(c)
        if iv:
            a = np.array(iv, dtype=np.float64)
            s, e, val = a[:, 0].astype(np.int64), a[:, 1].astype(np.int64), a[:, 2]
            nb = (e - s + BIN - 1) // BIN
            idx = np.repeat(s // BIN, nb) + (np.arange(nb.sum()) - np.repeat(np.cumsum(nb) - nb, nb))
            v[np.minimum(idx, n - 1)] = np.repeat(val, nb)
        v[~rd] = 0
        n1k = (n * BIN + 999) // 1000
        out.append(np.bincount(np.arange(n) // 20, weights=v, minlength=n1k)[:n1k])
    x = np.concatenate(out)
    if x.size != len(bins1k):
        raise RuntimeError("IgG 1 kb vector length mismatch")
    return x


def bg_bound(M100, shape100, good, q):
    s = M100[:, good] / M100.sum(axis=1, keepdims=True)
    g = shape100[good] / shape100[good].sum()
    r = s / g
    return np.quantile(r, q, axis=1)


def invariant_sets(lib, M10, key10, pk, variant, sel_units):
    """Choose invariant 10 kb bins from selection units only."""
    ok = (key10.rf.to_numpy() >= 0.5)
    cpm = M10 / lib.N.to_numpy()[:, None] * 1e6
    L = np.log2(cpm + 0.5)
    sel = lib.unit.isin(sel_units).to_numpy()
    ctrl = sel & (lib.genotype == "ctrl").to_numpy()
    if variant == "M9a":
        mean = L[ctrl].mean(axis=0)
        sd = L[ctrl].std(axis=0, ddof=1) if ctrl.sum() > 1 else None
        hi = ok & (mean >= np.quantile(mean[ok], 0.75))
        if sd is None:
            raise RuntimeError("M9a needs >=2 selection controls")
        stable = hi & (sd <= np.quantile(sd[hi], 0.25))
        if pk is not None:
            stable &= ~pk
        return stable
    # M9b: genotype-stable on selection units
    d = []
    for u in sel_units:
        m = (lib.unit == u).to_numpy()
        lm = L[m & (lib.genotype == "mut").to_numpy()].mean(axis=0)
        lc = L[m & (lib.genotype == "ctrl").to_numpy()].mean(axis=0)
        d.append(lm - lc)
    d = np.mean(d, axis=0)
    mean = L[sel].mean(axis=0)
    hi = ok & (mean >= np.quantile(mean[ok], 0.5))
    dev = np.abs(d - np.median(d[hi]))
    return hi & (dev <= np.quantile(dev[hi], 0.25))


def near_changes(system, mark, key10, suffix):
    """10 kb bins within 20 kb of the mark's DiffBind up/down peaks (adult)."""
    if system != "adult":
        return None
    p = pd.read_csv(SCRATCH / "counts" / f"peaks_{system}_{mark}.tsv", sep="\t")
    p = p[p.label.isin(["up", "down"])]
    flag = np.zeros(len(key10), dtype=bool)
    starts = key10.start.to_numpy()
    chrom = key10.chrom.to_numpy()
    base = {c: np.flatnonzero(chrom == c)[0] for c in CHROMS}
    for r in p.itertuples():
        lo = max(r.start - 20000, 0) // 10000
        hi = (r.end + 20000) // 10000
        i0 = base[r.chrom]
        nmax = (chrom == r.chrom).sum()
        flag[i0 + lo: i0 + min(hi, nmax - 1) + 1] = True
    return flag


def main(suffix=""):
    lc = pd.read_csv(RES / f"library_counts{suffix}.tsv", sep="\t", dtype={"unit": str})
    lp = pd.read_csv(RES / f"lab_percentile{suffix}.tsv", sep="\t")
    rf = pd.read_csv(RES / f"r_factors{suffix}.tsv", sep="\t")
    A = []
    igg_cache = {}
    for (system, mark), lib in lc.groupby(["system", "mark"], sort=False):
        if mark == "input":
            continue
        lib = lib.reset_index(drop=True)
        tag = f"{system}_{mark}{suffix}"
        a = pd.DataFrame({"name": lib.name, "system": system, "mark": mark, "unit": lib.unit,
                          "genotype": lib.genotype, "N": lib.N})
        a["M1_depth"] = 0.0
        lpm = lp.set_index("name").reindex(lib.name)
        a["M2a_lab_tracks"] = lpm.a_lab_track.to_numpy() if "a_lab_track" in lpm else np.nan
        a["M2b_lab_rule_fragments"] = lpm.a_lab_frag.to_numpy()
        rfm = rf.set_index("name").reindex(lib.name)
        for c in ["a_M3_tmm_peaks", "a_M3r_tmm_peaks_rip", "a_M4a_tmm_bins10k", "a_M4b_tmm_bins10k_peakfree", "a_M7_csif"]:
            a[c[2:]] = rfm[c].to_numpy()
        a["csif_QC"] = rfm.csif_QC.to_numpy()
        M10 = np.load(MAT / f"{tag}_bin10k.npy")
        key10 = pd.read_csv(MAT / f"{system}_bins10k.tsv.gz", sep="\t")
        ok10 = key10.rf.to_numpy() >= 0.5
        s5, n5 = median_of_ratios(M10[:, ok10])
        a["M5_median_ratio_bins10k"] = np.log2(lib.N.to_numpy() / s5)
        a["M6a_unmarked_far100"] = -np.log2(lib.n_far100 / lib.N)
        a["M6b_unmarked_far100_noDB"] = -np.log2(lib.n_far100_nodb / lib.N)
        # M8 background-shape bound
        M1k = np.load(MAT / f"{tag}_bin1k.npy")
        bins1k = pd.read_csv(MAT / f"{system}_bins1k.tsv.gz", sep="\t")
        M100, rf100, w, k = windows_100k(bins1k, M1k)
        terr = np.bincount(w, weights=bins1k.rf.to_numpy(), minlength=k)
        shapes = {"territory": terr}
        if system == "adult":
            for nm, p in IGG.items():
                if nm not in igg_cache:
                    igg_cache[nm] = igg_1k(p, bins1k, "adult")
                shapes[nm] = np.bincount(w, weights=igg_cache[nm], minlength=k)
        else:
            inp = lc[(lc.system == "esc") & (lc.mark == "input")]
            Mi = np.load(MAT / f"esc_input{suffix}_bin1k.npy")
            for gt in ["ctrl", "mut"]:
                j = np.flatnonzero((inp.genotype == gt).to_numpy())[0]
                shapes[f"input_{gt}"] = np.bincount(w, weights=Mi[j], minlength=k)
        for nm, sh in shapes.items():
            good = (rf100 >= 0.5) & (sh > np.quantile(sh[rf100 >= 0.5], 0.05))
            for q in [0.005, 0.01, 0.05]:
                if nm.startswith("input_"):
                    # per-genotype input shape for each genotype's libraries
                    gt = nm.split("_")[1]
                    b = bg_bound(M100, sh, good, q)
                    col = f"M8_bound_input_own_q{q:g}"
                    if col not in a:
                        a[col] = np.nan
                    sel = (lib.genotype == gt).to_numpy()
                    a.loc[sel, col] = -np.log2(b[sel])
                    col2 = f"M8_bound_input_{gt}_q{q:g}"
                    a[col2] = -np.log2(b)
                else:
                    a[f"M8_bound_{nm}_q{q:g}"] = -np.log2(bg_bound(M100, sh, good, q))
        # M9 invariant sets, held out
        units = sorted(lib.unit.unique())
        pk = near_changes(system, mark, key10, suffix)
        for variant in ["M9a", "M9b"]:
            acc = {n: [] for n in lib.name}
            nsel = []
            # adult: select on two collection dates, evaluate on the rest (6 splits for 4 dates, 3 for 3 dates);
            # ESC: select on one submission pair, evaluate on the other
            k_sel = 2 if system == "adult" else 1
            for sel_units in itertools.combinations(units, k_sel):
                ev = [u for u in units if u not in sel_units]
                if variant == "M9a" and ((lib.unit.isin(sel_units)) & (lib.genotype == "ctrl")).sum() < 2:
                    # ESC: one control per pair; stability uses both controls (not held out), signal from selection pair
                    inv = invariant_sets(lib, M10, key10, pk, variant, units)
                else:
                    inv = invariant_sets(lib, M10, key10, pk, variant, list(sel_units))
                nsel.append(int(inv.sum()))
                share = M10[:, inv].sum(axis=1) / lib.N.to_numpy()
                for i, n in enumerate(lib.name):
                    if lib.unit[i] in ev:
                        acc[n].append(-np.log2(share[i]))
            a[f"{variant}_invariant_heldout"] = [np.mean(acc[n]) if acc[n] else np.nan for n in lib.name]
            print(system, mark, variant, "invariant bins per split:", nsel, flush=True)
        A.append(a)
    A = pd.concat(A, ignore_index=True)
    A.to_csv(RES / f"library_scales{suffix}.tsv", sep="\t", index=False)
    methods = [c for c in A.columns if c.startswith("M")]
    # genotype offsets S per unit and the resulting class effects
    S_rows, E_rows = [], []
    for (system, mark), a in A.groupby(["system", "mark"], sort=False):
        lib = lc[(lc.system == system) & (lc.mark == mark)].reset_index(drop=True)
        se = share_effects(lib)
        for m in methods:
            v = a[m].to_numpy(dtype=float)
            if np.all(np.isnan(v)):
                continue
            S = unit_offsets(v, a)
            for u, s in S.items():
                S_rows.append(dict(system=system, mark=mark, method=m, unit=u, S=s))
            e = se.merge(S.rename_axis("unit").reset_index(), on="unit")
            e["effect"] = e.share_effect + e.S
            e["system"], e["mark"], e["method"] = system, mark, m
            E_rows.append(e)
    S = pd.DataFrame(S_rows)
    S.to_csv(RES / f"genotype_offsets_by_unit{suffix}.tsv", sep="\t", index=False)
    E = pd.concat(E_rows)
    E.to_csv(RES / f"class_effects_by_unit{suffix}.tsv", sep="\t", index=False)
    summ = S.groupby(["system", "mark", "method"]).S.agg(["mean", "std", "min", "max", "count"]).reset_index()
    summ.to_csv(RES / f"genotype_offsets_summary{suffix}.tsv", sep="\t", index=False)
    Em = E.groupby(["system", "mark", "method", "cls"]).effect.mean().unstack("cls").reset_index()
    Em.to_csv(RES / f"class_effects_summary{suffix}.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(summ.round(3).to_string(index=False))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "")
