# research/reviews/opus_audit/rederive_me3_compartment/compare_opus.py
"""After the freeze (FREEZE.md): compare the blind compartment-matched contrasts with Opus's.

1. Recompute Opus's per-unit matched contrasts from Opus's own count tables
   (ub_composition/compartment/counts_*.tsv.gz, territory_bins.tsv) with the aggregation in
   ub_composition/code/compartment_matched.py (re-implemented here; Opus's script writes into
   its own folder and is not run). Check the unit means against Opus's matched_contrasts.tsv.
2. Replicate Opus's specification on the blind counts and labels ("replica") and compare per unit.
3. Decompose the blind-primary minus Opus difference by switching one specification element at a time.
Writes only into this folder.
"""
import glob, time, itertools
import numpy as np, pandas as pd
from common import libraries, load_counts, load_territory, pc1_values, HERE

OPUS = "/data2/codex/research/investigations/ub_composition/compartment/"
OUT = f"{HERE}/results"
MARK = {"ub_adult": ("ub", "adult"), "ring1b_adult": ("ring1b", "adult"), "me3_p12": ("me3", "P12"), "me1_adult": ("me1", "adult")}
SIDES = {"A": (3, 4), "B": (0, 1), "all": (0, 1, 2, 3, 4)}  # zero-based quintiles as in Opus


def log(m):
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), m, flush=True)


def matched(g, TT, pseudo, zero_rule, thin=None):
    """g: rows (lib, mark, age, unit, genotype, cls2, pcq, dist, n, tot) for cells with n>0 only (Opus's
    table convention) -- or with explicit zeros if zero_rule == 'zeros'. Returns per-unit contrasts."""
    g = g.copy()
    if zero_rule == "zeros":
        # complete the table with zero counts for every library x cell present anywhere in the assay
        keys = ["mark", "age", "cls2", "pcq", "dist"]
        cells = g[keys].drop_duplicates()
        libs = g[["lib", "mark", "age", "unit", "genotype", "tot"]].drop_duplicates()
        full = libs.merge(cells, on=["mark", "age"])
        g = full.merge(g[["lib"] + keys + ["n"]], on=["lib"] + keys, how="left").fillna({"n": 0})
    if thin is not None:
        mn = g.groupby(["mark", "age", "pcq", "dist", "cls2"]).n.min().unstack("cls2")
        bad = mn[(mn["me3_only"] < thin) | (mn["quiet"] < thin)].index
        g = g.set_index(["mark", "age", "pcq", "dist"]).drop(index=bad, errors="ignore").reset_index()
    g["l"] = np.log2((g.n + pseudo) / g.tot) if pseudo > 0 else np.log2(g.n.where(g.n > 0) / g.tot)
    m = g.groupby(["mark", "age", "unit", "genotype", "cls2", "pcq", "dist"]).l.mean().unstack("genotype").dropna()
    e = (m["mut"] - m["ctrl"]).unstack("cls2")
    d = (e["me3_only"] - e["quiet"]).dropna().reset_index(name="c")
    d["w"] = [TT.get(("me3_only", q, s), 0) for q, s in zip(d.pcq, d.dist)]
    d = d[d.w > 0]
    rows = []
    for side, qs in SIDES.items():
        x = d[d.pcq.isin(qs)]
        for (mark, age, unit), z in x.groupby(["mark", "age", "unit"]):
            rows.append(dict(mark=mark, age=age, unit=unit, side=side, value=np.average(z.c, weights=z.w),
                             n_strata=len(z), domain_bins=int(z.w.sum())))
    return pd.DataFrame(rows)


def opus_from_their_counts():
    C = pd.concat([pd.read_csv(f, sep="\t", dtype={"unit": str}) for f in sorted(glob.glob(OPUS + "counts_*.tsv.gz"))])
    C = C[(C.cls != "unreadable") & (C.pc_ref == "adultPC1") & (C.pcq >= 0)]
    tot = C.groupby("name").n.sum()  # as in Opus: readable total after dropping bins without PC1
    C["cls2"] = C.cls.replace({"quiet_inter": "quiet", "quiet_genic": "quiet"})
    g = C.groupby(["name", "mark", "age", "unit", "genotype", "cls2", "pcq", "dist"]).n.sum().reset_index()
    g = g.rename(columns={"name": "lib"})
    g["tot"] = g.lib.map(tot)
    T = pd.read_csv(OPUS + "territory_bins.tsv", sep="\t")
    T["cls2"] = T.cls.replace({"quiet_inter": "quiet", "quiet_genic": "quiet"})
    TT = T.groupby(["cls2", "pcq", "dist"]).bins.sum()
    return g, TT, C


def blind_table(qspec, dspec):
    """Blind counts aggregated to (lib, cls2, pcq, dist) under a given quintile and distance spec."""
    pcv = pc1_values()
    terr = load_territory()
    if qspec == "opus_qcut25_all":
        q = pd.qcut(pd.Series(pcv), 5, labels=False).to_numpy()
        qmap = {i + 1: q[i] for i in range(len(pcv))}
    elif qspec == "bins50_territory_nozero":
        t = terr[(terr.cls > 0) & (terr.pc > 0)].groupby("pc").n.sum()
        v = pcv[t.index.to_numpy() - 1]; ok = np.isfinite(v) & (v != 0)
        pcs, v, w = t.index.to_numpy()[ok], v[ok], t.to_numpy()[ok]
        o = np.argsort(v); cw = np.cumsum(w[o]) / w.sum()
        cuts = np.array([v[o][np.searchsorted(cw, p)] for p in (0.2, 0.4, 0.6, 0.8)])
        qmap = dict(zip(pcs, np.searchsorted(cuts, v, side="right")))
    else:
        raise ValueError(qspec)
    dmap = {"opus": {0: "in_peak", 1: "0-5kb", 2: "5-20kb", 3: "5-20kb", 4: "20-100kb", 5: "20-100kb",
                     6: "100-500kb", 7: "100-500kb", 8: ">500kb"},
            "blind_primary": {0: "in_peak", 1: "0-5kb", 2: "5-20kb", 3: "5-20kb", 4: "20-50kb", 5: "50-100kb",
                              6: "100-500kb", 7: "100-500kb", 8: ">500kb"}}[dspec]
    libs = libraries()
    libs = libs[libs.assay.isin(MARK)]
    rows = []
    for _, r in libs.iterrows():
        d = load_counts(r.lib)
        d = d[d.cls > 0].copy()
        d["pcq"] = d.pc.map(qmap)
        d = d.dropna(subset=["pcq"])
        tot = d.n.sum()  # as in Opus: readable fragments in bins with an assigned quintile
        d = d[d.cls.isin([1, 6, 7])].copy()
        d["dist"] = d.db.map(dmap)
        d["cls2"] = np.where(d.cls == 1, "me3_only", "quiet")
        a = d.groupby(["cls2", "pcq", "dist"]).n.sum().reset_index()
        a = a[a.n > 0]
        mark, age = MARK[r.assay]
        a = a.assign(lib=r.lib, mark=mark, age=age, unit=str(r.unit), genotype=r.genotype, tot=tot)
        rows.append(a)
    g = pd.concat(rows)
    t = terr[terr.cls.isin([1, 6, 7])].copy()
    t["pcq"] = t.pc.map(qmap); t = t.dropna(subset=["pcq"])
    t["dist"] = t.db.map(dmap); t["cls2"] = np.where(t.cls == 1, "me3_only", "quiet")
    TT = t.groupby(["cls2", "pcq", "dist"]).n.sum()
    return g, TT


def unit_name(mark, unit):
    """Map blind unit labels to Opus unit labels."""
    if mark == "ring1b":
        return {"pair1_260810": "260810_pair1", "pair2_260810": "260810_pair2", "pair3_260810": "260810_pair3",
                "pair4_260430": "260430_pair5"}[unit]
    return unit


def main():
    log("1. Opus aggregation re-implemented on Opus's own counts")
    g, TT, C = opus_from_their_counts()
    op = matched(g, TT, pseudo=0.5, zero_rule="opus")
    op = op[op.mark.isin(["ub", "ring1b", "me3", "me1"])]
    op = op[~((op.mark == "ub") & (op.age == "P12")) & ~((op.mark == "me3") & (op.age == "adult"))]
    op.to_csv(f"{OUT}/opus_per_unit_from_opus_counts.tsv", sep="\t", index=False)
    ref = pd.read_csv(OPUS + "matched_contrasts.tsv", sep="\t")
    ref = ref[ref.focal == "me3_only"].replace({"pc": {"A(q3-4)": "A", "B(q0-1)": "B"}})
    chk = op.groupby(["mark", "age", "side"]).value.mean().reset_index().merge(
        ref.rename(columns={"pc": "side"})[["mark", "age", "side", "mean"]], on=["mark", "age", "side"])
    chk["abs_diff"] = (chk.value - chk["mean"]).abs()
    print(chk.round(5).to_string())
    log(f"max |re-implemented mean - Opus matched_contrasts mean| = {chk.abs_diff.max():.2e}")

    log("2. specifications on blind counts")
    specs = {
        "replica_opus": ("opus_qcut25_all", "opus", 0.5, "opus", None),
        "replica_but_zero_filled": ("opus_qcut25_all", "opus", 0.5, "zeros", None),
        "replica_but_no_pseudo_thin10": ("opus_qcut25_all", "opus", 0.0, "zeros", 10),
        "replica_but_dist_split_20_50_100": ("opus_qcut25_all", "blind_primary", 0.5, "opus", None),
        "replica_but_quintiles_bins50": ("bins50_territory_nozero", "opus", 0.5, "opus", None),
        "blind_primary": ("bins50_territory_nozero", "blind_primary", 0.0, "zeros", 10),
    }
    allres = []
    cache = {}
    for name, (qs, ds, ps, zr, th) in specs.items():
        if (qs, ds) not in cache:
            cache[(qs, ds)] = blind_table(qs, ds)
        gg, tt = cache[(qs, ds)]
        r = matched(gg, tt, pseudo=ps, zero_rule=zr, thin=th)
        r["spec"] = name
        r["unit"] = [unit_name(m, u) for m, u in zip(r.mark, r.unit)]
        allres.append(r)
        log(f"spec {name} done")
    R = pd.concat(allres)
    op2 = op.assign(spec="opus_reported")
    R = pd.concat([R, op2])
    R.to_csv(f"{OUT}/b_spec_comparison_per_unit.tsv", sep="\t", index=False)
    W = R.pivot_table(index=["mark", "age", "side", "unit"], columns="spec", values="value")
    for s in specs:
        W[f"diff_{s}"] = W[s] - W["opus_reported"]
    W.to_csv(f"{OUT}/b_spec_comparison_wide.tsv", sep="\t")
    pd.set_option("display.width", 250)
    print(W[["opus_reported", "replica_opus", "blind_primary", "diff_replica_opus", "diff_blind_primary"]].round(4).to_string())
    M = R.groupby(["spec", "mark", "age", "side"]).value.agg(["mean", lambda v: int((v < 0).sum()), "size"]).round(4)
    print(M.to_string())
    for s in specs:
        log(f"max |{s} - opus| per unit = {W[f'diff_{s}'].abs().max():.4f}; units beyond 0.03: {(W[f'diff_{s}'].abs() > 0.03).sum()}/{W[f'diff_{s}'].notna().sum()}")


if __name__ == "__main__":
    main()
