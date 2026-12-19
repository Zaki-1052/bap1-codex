# research/reviews/opus_audit/norm_compare/verify/code/analyze_v.py
"""Independent recomputation of norm_compare numbers from the verify counting pass (count_v.py).

Writes TSVs to verify/results/. Sections:
  gate      N and class counts against the unit's library_counts.tsv
  effects   adult H2AK119ub depth-scale share effects (date-paired, mean of dates)
  offsets   M5 median of ratios, M6a far-unmarked, M8 uniform and IgG1 bound (adult H2AK119ub, H3K27ac, H3K27me3)
  n4        background-bound windows: in-sample selection vs held-out-date and control-only selection
  esc       ChIP-Rx truth with and without input term; M5, M6a, M8 uniform on ESC
  n6        lab percentile rule on fragment coverage (p99), +/-1 count sensitivity
"""
import itertools
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig

V = Path("/data2/codex/research/reviews/opus_audit/norm_compare/verify")
RES = V / "results"
RES.mkdir(exist_ok=True)
CNT = Path("/data2/codex/work/scratch/opus_audit/norm_compare_verify/counts")
UNIT = Path("/data2/codex/research/reviews/opus_audit/norm_compare/results")
LIBS = pd.read_csv("/data2/codex/work/scratch/opus_audit/norm_compare_verify/libs.tsv", sep="\t", dtype=str)
CLS = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only", "unreadable"]
CHROMS = [f"chr{i}" for i in range(1, 20)]
BIN = 50
LAB_ADULT = Path("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz")
LAB_MASK = Path("/data2/codex/repos/mariner_hi-c/lab/pipeline-scripts/media_normalization/manual.mask.ultimate.bed")
IGG1 = Path("/data2/codex/repos/new/igv/IgGnegCtrl1.bw")
GENES = Path("/data2/codex/repos/mariner_hi-c/biomodal/downstream/modality/mm10/gencode.vM25.mouse.genes.annotation.bed.gz")
SCALES = Path("/data2/codex/research/investigations/polycomb/results/conway_ev_scales.tsv")


def load(system, mark):
    sub = LIBS[(LIBS.system == system) & (LIBS.mark == mark)].reset_index(drop=True)
    d = [np.load(CNT / f"{n}.npz") for n in sub.name]
    sub["genotype"] = ["mut" if ("Mut" in n or "KO" in n) else "ctrl" for n in sub.name]
    sub["N"] = [int(x["N"]) for x in d]
    return sub, d


def offset(sub, a):
    """S per unit = mean_mut(a) - mean_ctrl(a)."""
    s = pd.Series(a, index=sub.index)
    out = {}
    for u, g in sub.groupby("unit"):
        out[u] = s[g.index[g.genotype == "mut"]].mean() - s[g.index[g.genotype == "ctrl"]].mean()
    return out


def effect(sub, x):
    """Date-paired mean-of-log2 genotype effect of per-library quantities x (shares)."""
    return offset(sub, np.log2(np.asarray(x, dtype=float)))


def median_of_ratios(M):
    keep = (M > 0).all(axis=0)
    L = np.log(M[:, keep])
    return np.exp(np.median(L - L.mean(axis=0), axis=1)), int(keep.sum())


def igg_100k(rf_len):
    """IgG1 bp-weighted coverage over readable 50 bp bins, summed in 100 kb windows (same windows as b100k)."""
    z = np.load(LAB_ADULT)
    bw = pyBigWig.open(str(IGG1))
    out = []
    for c in CHROMS:
        lab = z[f"lab_{c}"]
        n = lab.size
        v = np.zeros(n)
        iv = bw.intervals(c)
        if iv:
            a = np.asarray(iv, dtype=float)
            st, en, val = a[:, 0], a[:, 1], a[:, 2]
            # integral of coverage F(x) at every 50 bp boundary; bin sum = F(next) - F(this) (bp-weighted)
            cum = np.concatenate([[0.0], np.cumsum(val * (en - st))])
            p = np.arange(n + 1, dtype=float) * BIN
            j = np.searchsorted(en, p, side="right")
            F = cum[j]
            inside = (j < st.size)
            jj = np.minimum(j, st.size - 1)
            part = np.where(inside & (st[jj] < p), val[jj] * (p - st[jj]), 0.0)
            F = F + part
            v = np.diff(F)
        v[lab == 7] = 0
        k = 2000
        nb = (n + k - 1) // k
        out.append(np.bincount(np.arange(n) // k, weights=v, minlength=nb)[:nb])
    x = np.concatenate(out)
    if x.size != rf_len:
        raise RuntimeError("IgG window length mismatch")
    return x


def window_coords():
    z = np.load(LAB_ADULT)
    rows = []
    for c in CHROMS:
        n = z[f"lab_{c}"].size
        nb = (n + 1999) // 2000
        rows.append(pd.DataFrame({"chrom": c, "start": np.arange(nb) * 100_000}))
    return pd.concat(rows, ignore_index=True)


def bound(M100, shape, good, q):
    s = M100[:, good] / M100.sum(axis=1, keepdims=True)
    g = shape[good] / shape[good].sum()
    r = s / g
    return np.quantile(r, q, axis=1), r


def main():
    lc = pd.read_csv(UNIT / "library_counts.tsv", sep="\t", dtype={"unit": str}).set_index("name")
    # ---------------- gate
    gate = []
    for r in LIBS.itertuples():
        d = np.load(CNT / f"{r.name}.npz")
        if r.name not in lc.index:
            continue
        u = lc.loc[r.name]
        mine = d["cls"]
        theirs = np.array([u[f"n_{c}"] for c in CLS])
        gate.append(dict(name=r.name, system=r.system, mark=r.mark, N_mine=int(d["N"]), N_unit=int(u["N"]),
                         cls_max_absdiff=int(np.abs(mine - theirs).max()), hox_mine=int(d["hox"]), hox_unit=int(u["n_hox"]),
                         far100_mine=int(d["far100"]), far100_unit=int(u["n_far100"])))
    gate = pd.DataFrame(gate)
    gate.to_csv(RES / "gate_counts.tsv", sep="\t", index=False)
    print("GATE N equal:", (gate.N_mine == gate.N_unit).all(), "class max diff", gate.cls_max_absdiff.max(),
          "hox equal", (gate.hox_mine == gate.hox_unit).all(), "far100 max rel diff",
          float(((gate.far100_mine - gate.far100_unit).abs() / gate.far100_unit).max()))

    # ---------------- adult offsets and effects
    rows_off, rows_eff = [], []
    coords = window_coords()
    igg = None
    for mark in ["H2AK119ub", "H3K27ac", "H3K27me3"]:
        sub, d = load("adult", mark)
        N = sub.N.to_numpy(float)
        if mark == "H2AK119ub":
            cls = np.vstack([x["cls"] for x in d])
            ovl = np.vstack([x["ovl"] for x in d])
            hox = np.array([int(x["hox"]) for x in d])
            for name, x in [(c, cls[:, i]) for i, c in enumerate(CLS[:7])] + [("DB_up", ovl[:, 1]), ("DB_down", ovl[:, 2]),
                                                                              ("hox", hox)]:
                e = effect(sub, x / N)
                rows_eff.append(dict(mark=mark, cls=name, mean=np.mean(list(e.values())), **{f"d{k}": v for k, v in e.items()}))
        # M5 median of ratios on 10 kb bins with readable fraction >= 0.5, no zero
        M10 = np.vstack([x["b10k"] for x in d]).astype(float)
        rf10 = d[0]["rf10k"]
        sf, nk = median_of_ratios(M10[:, rf10 >= 0.5])
        a5 = np.log2(N / sf)
        # M6a far-unmarked (my mask from control peak BEDs)
        far = np.array([int(x["far100"]) for x in d], dtype=float)
        a6 = -np.log2(far / N)
        # M8 uniform territory and IgG1 bounds
        M100 = np.vstack([x["b100k"] for x in d]).astype(float)
        rf100 = d[0]["rf100k"]
        terr = rf100 * 100_000
        if igg is None:
            igg = igg_100k(rf100.size)
        res = {"M5_median_ratio": a5, "M6a_far_unmarked": a6}
        for nm, sh in [("territory", terr), ("IgG1", igg)]:
            good = (rf100 >= 0.5) & (sh > np.quantile(sh[rf100 >= 0.5], 0.05))
            for q in [0.005, 0.01, 0.05]:
                b, _ = bound(M100, sh, good, q)
                res[f"M8_{nm}_q{q:g}"] = -np.log2(b)
        for m, a in res.items():
            o = offset(sub, a)
            rows_off.append(dict(system="adult", mark=mark, method=m, mean=np.mean(list(o.values())),
                                 sd_dates=np.std(list(o.values()), ddof=1), **{f"d{k}": v for k, v in o.items()}))
        if mark == "H2AK119ub":
            n4(sub, M100, rf100, igg, terr, coords)
    pd.DataFrame(rows_eff).to_csv(RES / "adult_ub_depth_effects.tsv", sep="\t", index=False)
    off = pd.DataFrame(rows_off)
    off.to_csv(RES / "adult_offsets.tsv", sep="\t", index=False)
    print(pd.DataFrame(rows_eff)[["cls", "mean"]].to_string())
    print(off[["mark", "method", "mean", "sd_dates"]].to_string())
    esc()
    n6()


def n4(sub, M100, rf100, igg, terr, coords):
    """Selection-circularity test for the background-bound windows (IgG1 shape, q = 0.01)."""
    genes = pd.read_csv(GENES, sep="\t")
    genes["chrom"] = "chr" + genes.Chromosome.astype(str)
    fam = genes[genes.Name.astype(str).str.match(r"^(Olfr|Vmn1r|Vmn2r|Mup\d|Skint|Esp\d|Scgb|Klk1b|Defb|Obp|Tas2r)")]
    chemo = np.zeros(len(coords), dtype=bool)
    for r in fam.itertuples():
        idx = coords.index[(coords.chrom == r.chrom) & (coords.start < r.End) & (coords.start + 100_000 > r.Start)]
        chemo[idx] = True
    out = []
    for nm, sh in [("IgG1", igg), ("territory", terr)]:
        good = (rf100 >= 0.5) & (sh > np.quantile(sh[rf100 >= 0.5], 0.05))
        thr, r = bound(M100, sh, good, 0.01)
        s = M100[:, good] / M100.sum(axis=1, keepdims=True)
        L = np.log2(s + 1e-12)
        setting = r <= thr[:, None]
        units = sorted(sub.unit.unique())

        def eff(units_eval, mask):
            es = []
            for u in units_eval:
                g = sub[sub.unit == u]
                es.append(L[g.index[g.genotype == "mut"]].mean(axis=0) - L[g.index[g.genotype == "ctrl"]].mean(axis=0))
            e = np.mean(es, axis=0)
            return e[mask].mean(), e.mean(), int(mask.sum())

        ch = chemo[good]
        # in-sample, as in the unit
        m = setting.any(axis=0)
        a, b, n = eff(units, m)
        out.append(dict(shape=nm, selection="in-sample, any of 12 libraries (unit)", eval_dates="all 4", n_windows=n,
                        mean_share_effect_selected=a, mean_share_effect_all=b, frac_chemo_selected=ch[m].mean(),
                        frac_chemo_all=ch.mean()))
        ctrl = (sub.genotype == "ctrl").to_numpy()
        m = setting[ctrl].any(axis=0)
        a, b, n = eff(units, m)
        out.append(dict(shape=nm, selection="in-sample, any control library only", eval_dates="all 4", n_windows=n,
                        mean_share_effect_selected=a, mean_share_effect_all=b, frac_chemo_selected=ch[m].mean(),
                        frac_chemo_all=ch.mean()))
        # held out: select on two dates (both genotypes, or controls only), evaluate on the other two
        for which in ["both genotypes", "controls only"]:
            accs, accb, ns, chs = [], [], [], []
            for sel in itertools.combinations(units, 2):
                ev = [u for u in units if u not in sel]
                rows = sub.unit.isin(sel).to_numpy()
                if which == "controls only":
                    rows = rows & ctrl
                m = setting[rows].any(axis=0)
                a, b, n = eff(ev, m)
                accs.append(a); accb.append(b); ns.append(n); chs.append(ch[m].mean())
            out.append(dict(shape=nm, selection=f"held out: 2 selection dates, {which}", eval_dates="other 2 (mean of 6 splits)",
                            n_windows=float(np.mean(ns)), mean_share_effect_selected=float(np.mean(accs)),
                            mean_share_effect_all=float(np.mean(accb)), frac_chemo_selected=float(np.mean(chs)),
                            frac_chemo_all=ch.mean(), split_range=f"{min(accs):.3f} to {max(accs):.3f}"))
        # random-window baseline for held-out difference: same size, random windows
    o = pd.DataFrame(out)
    o.to_csv(RES / "n4_bound_windows_selection.tsv", sep="\t", index=False)
    print(o.to_string())


def esc():
    s = pd.read_csv(SCALES, sep="\t")
    rows = []
    for mark, code in [("H2AK119ub", "ub"), ("H3K27me3", "tri"), ("H3K36me2", "di")]:
        sub, d = load("esc", mark)
        N = sub.N.to_numpy(float)
        sc = s.set_index("title").loc[sub.name]
        inp = s[s.mark == "input"].set_index("cell")
        # truth with input term: a = log2(N * 1e6 * fly_in / (fly_ip * mouse_in))
        fly_in = inp.loc[sc.cell, "fly_only"].to_numpy(float)
        mouse_in = inp.loc[sc.cell, "mouse_only"].to_numpy(float)
        fly_ip = sc.fly_only.to_numpy(float)
        a_true = np.log2(N * 1e6 * fly_in / (fly_ip * mouse_in))
        a_fly = np.log2(N * 1e6 / fly_ip)
        res = {"truth_rx_with_input": a_true, "truth_fly_only": a_fly,
               "truth_rx_table_factor": np.log2(N * sc.rx_factor.to_numpy(float))}
        M10 = np.vstack([x["b10k"] for x in d]).astype(float)
        rf10 = d[0]["rf10k"]
        sf, nk = median_of_ratios(M10[:, rf10 >= 0.5])
        res["M5_median_ratio"] = np.log2(N / sf)
        far = np.array([int(x["far100"]) for x in d], dtype=float)
        res["M6a_far_unmarked"] = -np.log2(far / N)
        M100 = np.vstack([x["b100k"] for x in d]).astype(float)
        rf100 = d[0]["rf100k"]
        terr = rf100 * 100_000
        good = (rf100 >= 0.5) & (terr > np.quantile(terr[rf100 >= 0.5], 0.05))
        for q in [0.005, 0.01, 0.05]:
            b, _ = bound(M100, terr, good, q)
            res[f"M8_territory_q{q:g}"] = -np.log2(b)
        for m, a in res.items():
            o = offset(sub, a)
            rows.append(dict(mark=mark, method=m, pair1=o["pair1"], pair2=o["pair2"]))
    e = pd.DataFrame(rows)
    e.to_csv(RES / "esc_recomputed.tsv", sep="\t", index=False)
    print(e.to_string())


def type7(v, q):
    return float(np.quantile(v, q, method="linear"))


def n6():
    sub, d = load("adult", "H2AK119ub")
    covs = [np.load(CNT / f"{n}_cov50.npy", mmap_mode="r") for n in sub.name]
    z = np.load(LAB_ADULT)
    sizes = [z[f"lab_{c}"].size for c in CHROMS]
    off = np.concatenate([[0], np.cumsum(sizes)])
    keep = np.ones(off[-1], dtype=bool)
    m = pd.read_csv(LAB_MASK, sep="\t", header=None, usecols=[0, 1, 2], names=["c", "s", "e"])
    for i, c in enumerate(CHROMS):
        for s0, e0 in zip(m[m.c == c].s, m[m.c == c].e):
            keep[off[i] + s0 // BIN: off[i] + (e0 - 1) // BIN + 1] = False
    union = np.zeros(off[-1], dtype=bool)
    for c in covs:
        union |= np.asarray(c) > 0
    union &= keep
    p99 = np.array([type7(np.asarray(c)[union].astype(np.float64), 0.99) for c in covs])
    # unique fragments (kept, all autosomal) as the N of the rule (the rule divides coverage by p99; the depth scale
    # divides by readable N)
    N = sub.N.to_numpy(float)
    a = np.log2(N) - np.log2(p99)
    o = offset(sub, a)
    rows = [dict(name=n, unit=u, genotype=g, N=int(x), p99=p) for n, u, g, x, p in zip(sub.name, sub.unit, sub.genotype, N, p99)]
    pd.DataFrame(rows).to_csv(RES / "n6_p99.tsv", sep="\t", index=False)
    print(pd.DataFrame(rows).to_string())
    print("M2b recomputed per date", o, "mean", np.mean(list(o.values())))
    # +/-1 count sensitivity on 2023-09-27
    g = sub[sub.unit == "2023-09-27"]
    i_m, i_c = g.index[g.genotype == "mut"][0], g.index[g.genotype == "ctrl"][0]
    sens = []
    for dm, dc in itertools.product([-1, 0, 1], [-1, 0, 1]):
        sens.append(dict(d_mut=dm, d_ctrl=dc, S=(np.log2(N[i_m]) - np.log2(p99[i_m] + dm)) - (np.log2(N[i_c]) - np.log2(p99[i_c] + dc))))
    pd.DataFrame(sens).to_csv(RES / "n6_pm1_first_pair.tsv", sep="\t", index=False)
    pd.DataFrame([dict(unit=k, S=v) for k, v in o.items()]).to_csv(RES / "n6_m2b_by_date.tsv", sep="\t", index=False)
    print(pd.DataFrame(sens).to_string())


if __name__ == "__main__":
    main()
