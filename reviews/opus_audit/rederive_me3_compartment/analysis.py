# research/reviews/opus_audit/rederive_me3_compartment/analysis.py
"""Blind re-derivation of
 (a) adult H3K27me3 share change at control active sites with vs without a DiffBind H2AK119ub-up call;
 (b) compartment- and distance-matched H3K27me3-only-domain minus quiet-chromatin contrasts.
Specification: SPECIFICATION.md (written before any count was computed). No Opus code consulted.
"""
import os, time, hashlib, itertools
import numpy as np, pandas as pd
from common import libraries, load_counts, load_territory, pc1_values, HERE

OUT = f"{HERE}/results"
UNIT = {"ub_adult": "unit", "me1_adult": "unit", "me3_p12": "unit", "ring1b_adult": "unit", "me3_adult": "pair"}


def log(msg):
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), msg, flush=True)


# ---------------------------------------------------------------- (a)
def part_a(libs):
    me3 = libs[libs.assay == "me3_adult"]
    defs = {
        # name: (selector for "with up" cell, selector for "no call" cell)
        "bin_active3_up_vs_none": (lambda d: (d.cls == 3) & (d.ovl == 1), lambda d: (d.cls == 3) & (d.ovl == 0)),
        "bin_K27acpeak_anyclass_up_vs_none": (lambda d: (d.cls > 0) & (d.ac == 1) & (d.ovl == 1),
                                              lambda d: (d.cls > 0) & (d.ac == 1) & (d.ovl == 0)),
        "bin_K27acpeak_activeclass_up_vs_none": (lambda d: (d.cls == 3) & (d.ac == 1) & (d.ovl == 1),
                                                 lambda d: (d.cls == 3) & (d.ac == 1) & (d.ovl == 0)),
        "wholepeak_K27ac_overlaps_up_vs_nocall": (lambda d: (d.cls > 0) & (d.acpk == 1),
                                                  lambda d: (d.cls > 0) & (d.acpk == 2)),
    }
    rows = []
    for _, r in me3.iterrows():
        d = load_counts(r.lib)
        tot = d.n[d.cls > 0].sum()
        for name, (fu, fn) in defs.items():
            nu, nn = d.n[fu(d)].sum(), d.n[fn(d)].sum()
            rows.append(dict(lib=r.lib, genotype=r.genotype, pair=r.pair, date=r.date, definition=name,
                             readable_total=tot, n_up=nu, n_none=nn, share_up=nu / tot, share_none=nn / tot))
    sh = pd.DataFrame(rows)
    sh.to_csv(f"{OUT}/a_me3_cell_shares_by_library.tsv", sep="\t", index=False)
    terr = load_territory()
    terr = terr[terr.cls > 0]
    tr = {name: (terr.n[fu(terr)].sum(), terr.n[fn(terr)].sum()) for name, (fu, fn) in defs.items()}
    out = []
    for name in defs:
        s = sh[sh.definition == name]
        c = s[s.genotype == "ctrl"].set_index("pair"); m = s[s.genotype == "mut"].set_index("pair")
        for pairing, mp in [("numbered", {1: 1, 2: 2, 3: 3, 4: 4}), ("swapped_2025", {1: 1, 2: 2, 3: 4, 4: 3})]:
            for p in (1, 2, 3, 4):
                eu = np.log2(m.loc[mp[p], "share_up"] / c.loc[p, "share_up"])
                en = np.log2(m.loc[mp[p], "share_none"] / c.loc[p, "share_none"])
                out.append(dict(definition=name, pairing=pairing, unit=f"Ctrl{p}/Mut{mp[p]}", date=c.loc[p, "date"],
                                up=eu, none=en, up_minus_none=eu - en, up_larger=bool(eu > en),
                                territory_bins_up=tr[name][0], territory_bins_none=tr[name][1]))
        # date-level (geometric mean of shares within date and genotype)
        s2 = s.assign(lu=np.log2(s.share_up), ln=np.log2(s.share_none))
        g = s2.groupby(["date", "genotype"])[["lu", "ln"]].mean().unstack("genotype")
        for dt in g.index:
            eu = g.loc[dt, ("lu", "mut")] - g.loc[dt, ("lu", "ctrl")]
            en = g.loc[dt, ("ln", "mut")] - g.loc[dt, ("ln", "ctrl")]
            out.append(dict(definition=name, pairing="date", unit=dt, date=dt, up=eu, none=en,
                            up_minus_none=eu - en, up_larger=bool(eu > en),
                            territory_bins_up=tr[name][0], territory_bins_none=tr[name][1]))
    res = pd.DataFrame(out)
    res.to_csv(f"{OUT}/a_me3_up_vs_none_effects.tsv", sep="\t", index=False)
    summ = res.groupby(["definition", "pairing"]).agg(mean_up=("up", "mean"), mean_none=("none", "mean"),
                                                       n_units=("up", "size"), n_up_larger=("up_larger", "sum")).reset_index()
    summ.to_csv(f"{OUT}/a_me3_up_vs_none_summary.tsv", sep="\t", index=False)
    return res, summ, sh


# ---------------------------------------------------------------- (b)
DSTRATA = {
    "primary": {2: "5-20", 3: "5-20", 4: "20-50", 5: "50-100", 6: "100-500", 7: "100-500", 8: ">500"},
    "fine": {2: "5-10", 3: "10-20", 4: "20-50", 5: "50-100", 6: "100-200", 7: "200-500", 8: ">500"},
    "incl_lt5": {1: "5-20", 2: "5-20", 3: "5-20", 4: "20-50", 5: "50-100", 6: "100-500", 7: "100-500", 8: ">500"},
    "coarse": {2: "5-50", 3: "5-50", 4: "5-50", 5: "50-500", 6: "50-500", 7: "50-500", 8: ">500"},
}


def quintile_map(terr, pcv, mode):
    """Return dict pc -> quintile (1..5) using adult_ctrl PC1 with cut-points over readable 50 bp bins
    (mode 'bins50') or over 25 kb PC1 bins having >=1 readable 50 bp bin (mode 'bins25')."""
    t = terr[(terr.cls > 0) & (terr.pc > 0)].groupby("pc").n.sum()
    v = pcv[t.index.to_numpy() - 1]
    ok = np.isfinite(v) & (v != 0)
    pcs, v, w = t.index.to_numpy()[ok], v[ok], t.to_numpy()[ok]
    if mode == "bins50":
        o = np.argsort(v); cw = np.cumsum(w[o]) / w.sum()
        cuts = [v[o][np.searchsorted(cw, q)] for q in (0.2, 0.4, 0.6, 0.8)]
    else:
        cuts = list(np.quantile(v, [0.2, 0.4, 0.6, 0.8]))
    q = np.searchsorted(np.array(cuts), v, side="right") + 1
    return dict(zip(pcs, q)), dict(zip(pcs, np.sign(v))), cuts


def strata_table(d, qmap, smap, dmap):
    d = d[(d.cls.isin([1, 6, 7])) & (d.db.isin(list(dmap)))].copy()
    d["q"] = d.pc.map(qmap)
    d["sign"] = d.pc.map(smap)
    d = d.dropna(subset=["q"])
    d["ds"] = d.db.map(dmap)
    d["grp"] = np.where(d.cls == 1, "D", "Q")
    return d.groupby(["q", "sign", "ds", "grp"]).n.sum()


def part_b(libs, terr, pcv):
    """Counts are aggregated to the stratification level in each library first; shares are
    stratum count / library readable total; date units use the mean of log2 shares (geometric
    mean) within genotype; d_s = log2 R_D,s - log2 R_Q,s."""
    results = []
    assays = ["ub_adult", "ring1b_adult", "me3_p12", "me1_adult", "me3_adult"]
    qmaps = {m: quintile_map(terr, pcv, m) for m in ("bins50", "bins25")}
    for m, (_, _, cuts) in qmaps.items():
        log(f"PC1 quintile cut-points ({m}): {np.round(cuts, 4).tolist()}")
    lib_counts = {r.lib: load_counts(r.lib) for _, r in libs[libs.assay.isin(assays)].iterrows()}
    totals = {k: v.n[v.cls > 0].sum() for k, v in lib_counts.items()}
    sides = {"quintile": (("A", (4, 5), None), ("B", (1, 2), None), ("pooled", (1, 2, 3, 4, 5), None)),
             "sign": (("A_sign", (1, 2, 3, 4, 5), 1.0), ("B_sign", (1, 2, 3, 4, 5), -1.0),
                      ("pooled_sign", (1, 2, 3, 4, 5), None))}
    for qmode, dmode in itertools.product(("bins50", "bins25"), DSTRATA):
        qmap, smap, _ = qmaps[qmode]
        dmap = DSTRATA[dmode]
        T0 = strata_table(terr, qmap, smap, dmap).unstack("grp").fillna(0)
        C0 = {lib: strata_table(d, qmap, smap, dmap).unstack("grp").reindex(T0.index).fillna(0)
              for lib, d in lib_counts.items()}
        for split in ("quintile", "sign"):
            lev = ["q", "ds"] if split == "quintile" else ["q", "sign", "ds"]
            T = T0.groupby(level=lev).sum()
            C = {lib: c.groupby(level=lev).sum() for lib, c in C0.items()}
            for assay in assays:
                la = libs[libs.assay == assay]
                mins = pd.concat([C[l][["D", "Q"]].min(axis=1) for l in la.lib], axis=1).min(axis=1)
                keep = (mins >= 10) & (T["D"] > 0) & (T["Q"] > 0)
                for unit, lu in la.groupby(UNIT[assay]):
                    lg = {}
                    for g, lg_ in lu.groupby("genotype"):
                        lg[g] = sum(np.log2(C[l][["D", "Q"]].where(C[l][["D", "Q"]] > 0) / totals[l]) for l in lg_.lib) / len(lg_)
                    dD = lg["mut"]["D"] - lg["ctrl"]["D"]
                    dQ = lg["mut"]["Q"] - lg["ctrl"]["Q"]
                    gD_ctrl, gD_mut = 2 ** lg["ctrl"]["D"], 2 ** lg["mut"]["D"]
                    for side, qset, sgn in sides[split]:
                        sel = T.index.get_level_values("q").isin(qset) & keep.to_numpy()
                        allsel = T.index.get_level_values("q").isin(qset) & (T["D"] > 0).to_numpy()
                        if sgn is not None:
                            sel &= T.index.get_level_values("sign") == sgn
                            allsel &= T.index.get_level_values("sign") == sgn
                        if sel.sum() == 0:
                            continue
                        for wmode in ("territory", "ctrl_fragments"):
                            w = T["D"][sel] if wmode == "territory" else gD_ctrl[sel]
                            v_wmean = float(((dD[sel] - dQ[sel]) * w).sum() / w.sum())
                            v_ros = float(np.log2(gD_mut[sel].sum() / gD_ctrl[sel].sum())
                                          - np.log2((gD_ctrl[sel] * 2 ** dQ[sel]).sum() / gD_ctrl[sel].sum()))
                            for est, v in (("wmean", v_wmean), ("ratio_of_sums", v_ros)):
                                if est == "ratio_of_sums" and wmode != "ctrl_fragments":
                                    continue  # the ratio-of-sums estimator is inherently control-fragment weighted
                                results.append(dict(assay=assay, unit=unit, qmode=qmode, dmode=dmode, split=split,
                                                    weights=wmode, estimator=est, side=side, value=v,
                                                    n_strata=int(sel.sum()),
                                                    domain_bins_used=int(T["D"][sel].sum()),
                                                    domain_bins_in_side=int(T["D"][allsel].sum())))
        log(f"done qmode={qmode} dmode={dmode}")
    res = pd.DataFrame(results)
    res.to_csv(f"{OUT}/b_matched_contrasts_all_specs.tsv", sep="\t", index=False)
    # territory bookkeeping: domain bins by distance bin to the nearest control H3K27ac peak
    tt = terr[(terr.cls == 1)]
    tt.groupby("db").n.sum().rename("me3_only_bins").to_csv(f"{OUT}/b_domain_territory_by_distance_bin.tsv", sep="\t")
    return res


def main():
    os.makedirs(OUT, exist_ok=True)
    libs = libraries()
    log("part a")
    res_a, summ_a, _ = part_a(libs)
    print(summ_a.round(4).to_string())
    print(res_a[res_a.pairing != "swapped_2025"].round(4).to_string())
    log("part b")
    terr = load_territory()
    pcv = pc1_values()
    res_b = part_b(libs, terr, pcv)
    prim = res_b[(res_b.qmode == "bins50") & (res_b.dmode == "primary") & (res_b.split == "quintile")
                 & (res_b.weights == "territory") & (res_b.estimator == "wmean")]
    print(prim.pivot_table(index=["assay", "unit"], columns="side", values="value").round(4).to_string())
    print(prim.groupby(["assay", "side"]).value.agg(mean="mean", n_negative=lambda v: int((v < 0).sum()), n="size").round(4).to_string())
    for f in sorted(os.listdir(OUT)):
        h = hashlib.sha256(open(f"{OUT}/{f}", "rb").read()).hexdigest()
        log(f"sha256 {f} {h}")


if __name__ == "__main__":
    main()
