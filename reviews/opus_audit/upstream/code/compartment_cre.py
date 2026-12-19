# research/reviews/opus_audit/upstream/code/compartment_cre.py
"""Audit check (upstream unit, item 6, stratified results): O3 (compartment_axis.py) does not filter
the Math1-Cre artifact regions, and the lab control consensus peak sets contain no peaks in
chr8:30-43 Mb (they were subtracted with chr6_chr8_artifacts.bed), so ~7.3 Mb of readable haplotype
block is labelled quiet and lies >500 kb from any control H3K27ac interval. This reruns the O3 tables
(quiet share by adult control PC1 quintile, by distance stratum, and the matched domain-minus-quiet and
active-minus-quiet contrasts of compartment_matched.py) with and without the Cre regions.
Uses the original compartment_axis.libraries() and bin_annotations() unchanged (imported).
Usage: python compartment_cre.py ub   (marks: ub, ring1b, me3, ...; adult PC1 only)
Outputs: results/compartment_cre_<marks>_{counts,summary,matched}.tsv
"""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

SRC = Path("/data2/codex/research/investigations/ub_composition/code/compartment_axis.py")
spec = importlib.util.spec_from_file_location("compartment_axis", SRC)
ca = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ca)

BIN = 50
CRE = "/data2/codex/repos/mariner_hi-c/tads/cre_artifact_blacklist.bed"
OUT = Path(__file__).resolve().parents[1] / "results"
CLASSES = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only", "unreadable"]


def cre_masks(ann):
    cre = pd.read_csv(CRE, sep="\t", header=None, names=["chrom", "start", "end", "name"])
    m = {c: np.zeros(ann[c][0].size, dtype=np.uint8) for c in ann}
    for r in cre.itertuples():
        m[r.chrom][r.start // BIN:(r.end - 1) // BIN + 1] = 1
    return m


def count(path, ann, cm):
    t = pq.read_table(path, columns=["ch", "left", "span", "mapq"]).to_pandas()
    t = t[t.mapq >= 30].drop_duplicates(["ch", "left", "span"])
    tot = np.zeros((8, 256, 6, 2), dtype=np.int64)
    for ch, sub in t.groupby("ch"):
        c = f"chr{int(ch)}"
        lab, qa, qp, ds = ann[c]
        b = np.minimum((sub.left.to_numpy(np.int64) + sub.span.to_numpy(np.int64) // 2) // BIN, lab.size - 1)
        np.add.at(tot, (lab[b], qa[b], ds[b], cm[c][b]), 1)
    return tot


def effects(df, keys, totals):
    g = df.groupby(["name", "mark", "age", "unit", "genotype"] + keys).n.sum().reset_index()
    g["l"] = np.log2((g.n / g.name.map(totals)).clip(lower=1e-12))
    m = g.groupby(["mark", "age", "unit", "genotype"] + keys).l.mean().unstack("genotype").dropna()
    m["eff"] = m["mut"] - m["ctrl"]
    return m.eff.reset_index().groupby(["mark", "age"] + keys).eff.agg(
        mean="mean", n_units="count", n_neg=lambda x: int((x < 0).sum())).reset_index()


def matched(C, T):
    C = C.copy()
    C["cls2"] = C.cls.replace({"quiet_inter": "quiet", "quiet_genic": "quiet"})
    tot = C.groupby("name").n.sum()
    g = C.groupby(["name", "mark", "age", "unit", "genotype", "cls2", "pcq", "dist"]).n.sum().reset_index()
    g["l"] = np.log2((g.n + 0.5) / g.name.map(tot))
    m = g.groupby(["mark", "age", "unit", "genotype", "cls2", "pcq", "dist"]).l.mean().unstack("genotype").dropna()
    m["eff"] = m.mut - m.ctrl
    e = m.eff.unstack("cls2")
    T = T.copy()
    T["cls2"] = T.cls.replace({"quiet_inter": "quiet", "quiet_genic": "quiet"})
    TT = T.groupby(["cls2", "pcq", "dist"]).bins.sum()
    rows = []
    for focal in ["me3_only", "active", "ub_other", "flank"]:
        if focal not in e.columns:
            continue
        d = (e[focal] - e["quiet"]).dropna().reset_index()
        d["w"] = [TT.get((focal, q, s), 0) for q, s in zip(d.pcq, d.dist)]
        d = d[d.w > 0]
        for pcAB, sel in [("all", d.pcq >= 0), ("B(q0-1)", d.pcq <= 1), ("A(q3-4)", d.pcq >= 3)]:
            x = d[sel]
            u = x.groupby(["mark", "age", "unit"]).apply(lambda z: np.average(z[0], weights=z.w), include_groups=False)
            for (mark, age), uu in u.groupby(level=["mark", "age"]):
                rows.append({"focal": focal, "pc": pcAB, "mark": mark, "age": age, "mean": uu.mean(),
                             "n_units": len(uu), "n_neg": int((uu < 0).sum())})
    return pd.DataFrame(rows)


def main():
    marks = sys.argv[1].split(",")
    libs = ca.libraries()
    libs = libs[libs.mark.isin(marks) & (libs.age == "adult")]
    ann = ca.bin_annotations()
    cm = cre_masks(ann)
    rows = []
    for _, r in libs.iterrows():
        tot = count(r.path, ann, cm)
        for ci, qi, di, ki in np.argwhere(tot > 0):
            rows.append({"name": r["name"], "mark": r.mark, "age": r.age, "unit": r.unit, "genotype": r.genotype,
                         "cls": CLASSES[ci], "pcq": int(qi) if qi < 255 else -1, "dist": ca.DIST_LAB[di],
                         "cre": int(ki), "n": int(tot[ci, qi, di, ki])})
        print(r["name"], file=sys.stderr, flush=True)
    C = pd.DataFrame(rows)
    tag = "_".join(marks)
    C.to_csv(OUT / f"compartment_cre_{tag}_counts.tsv.gz", sep="\t", index=False)
    terr = []
    for c in ca.CHROMS:
        lab, qa, qp, ds = ann[c]
        key = pd.DataFrame({"cls": lab, "pcq": qa.astype(int), "dist": ds, "cre": cm[c]})
        gg = key.value_counts().reset_index(name="bins")
        terr.append(gg)
    T = pd.concat(terr).groupby(["cls", "pcq", "dist", "cre"]).bins.sum().reset_index()
    T["cls"] = T.cls.map(dict(enumerate(CLASSES)))
    T["pcq"] = T.pcq.replace(255, -1)
    T["dist"] = T.dist.map(dict(enumerate(ca.DIST_LAB)))
    T.to_csv(OUT / f"compartment_cre_{tag}_territory.tsv", sep="\t", index=False)
    summ, mats = [], []
    for version, keep in [("with_cre", lambda d: d), ("no_cre", lambda d: d[d.cre == 0])]:
        A = keep(C[C.cls != "unreadable"])
        totals = A.groupby("name").n.sum()
        quiet = A[A.cls.isin(["quiet_inter", "quiet_genic"])]
        s1 = effects(quiet[quiet.pcq >= 0], ["pcq"], totals).assign(table="quiet_by_PC1q")
        s2 = effects(quiet, ["dist"], totals).assign(table="quiet_by_dist")
        summ.append(pd.concat([s1, s2]).assign(version=version))
        mats.append(matched(A[A.pcq >= 0], keep(T)).assign(version=version))
        print(version, "Cre-block quiet territory Mb:",
              round(T[(T.cre == 1) & T.cls.isin(["quiet_inter", "quiet_genic"])].bins.sum() * BIN / 1e6, 3), file=sys.stderr)
    S = pd.concat(summ)
    M = pd.concat(mats)
    S.to_csv(OUT / f"compartment_cre_{tag}_summary.tsv", sep="\t", index=False)
    M.to_csv(OUT / f"compartment_cre_{tag}_matched.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    for t in S.table.unique():
        x = S[S.table == t]
        k = "pcq" if t == "quiet_by_PC1q" else "dist"
        print(f"\n== {t}")
        print(x.pivot_table(index=["mark", "version"], columns=k, values="mean").round(4).to_string())
    print("\n== matched contrasts (mean over units)")
    print(M.pivot_table(index=["focal", "mark", "version"], columns="pc", values="mean").round(4).to_string())
    terr_far = T[(T.dist == ">500kb") & T.cls.isin(["quiet_inter", "quiet_genic"])].groupby("cre").bins.sum() * BIN / 1e6
    print("\nquiet territory >500kb from control H3K27ac, Mb, by Cre flag:", terr_far.round(3).to_dict())
    tb = T[(T.pcq >= 0) & (T.pcq <= 1) & T.cls.isin(["quiet_inter", "quiet_genic"])].groupby("cre").bins.sum() * BIN / 1e6
    print("quiet territory in PC1 quintiles 0-1 (B), Mb, by Cre flag:", tb.round(3).to_dict())


if __name__ == "__main__":
    main()
