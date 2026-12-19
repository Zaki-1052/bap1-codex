# research/reviews/opus_audit/rederive_me3_compartment/full_pairs_check.py
"""Post-freeze check prompted by a row-count discrepancy: the RING1B and P12 H3K27me3 parquets in
work/retained/opus/fragments/ were made by research/code/opus/bam_fragments.py, which keeps read-1
records of proper pairs with TLEN > 0 only, i.e. only pairs whose read 1 is the leftmost mate
(about half of all pairs). The polycomb delegate's parquets of the same BAMs
(work/retained/polycomb/bam_fragments/) hold every proper pair (column fwd_r1).

1. Identity: map each half-pair parquet to its full-pair parquet (key containment) and check that
   the full set restricted to fwd_r1 == 1 has the same keys as the half set.
2. Count the full-pair parquets with the blind counting rule (count_fragments.count_lib).
3. Matched domain-minus-quiet contrasts (Opus specification and blind primary) and class-level
   effects, half-pair vs full-pair, per unit.
"""
import os, time
import numpy as np, pandas as pd, pyarrow.parquet as pq
import count_fragments as cf
from common import decode, load_territory, pc1_values, HERE

FULL = "/data2/codex/work/retained/polycomb/bam_fragments/"
HALF = "/data2/codex/work/retained/opus/fragments/"
CNTF = "/data2/codex/work/scratch/opus_audit/rederive_me3_compartment/counts_full"
OUT = f"{HERE}/results"
PAIRS = [  # half-pair parquet, full-pair parquet, assay, genotype, unit
    ("RING1B_260810_1_ctrl", "Ring1Bctrl1", "ring1b", "ctrl", "pair1_260810"),
    ("RING1B_260810_2_mut", "Ring1Bmut1", "ring1b", "mut", "pair1_260810"),
    ("RING1B_260810_3_ctrl", "Ring1Bctrl2", "ring1b", "ctrl", "pair2_260810"),
    ("RING1B_260810_4_mut", "Ring1Bmut2", "ring1b", "mut", "pair2_260810"),
    ("RING1B_260810_5_ctrl", "Ring1Bctrl3", "ring1b", "ctrl", "pair3_260810"),
    ("RING1B_260810_6_mut", "Ring1Bmut3", "ring1b", "mut", "pair3_260810"),
    ("RING1B_260430_9_ctrl", "Ring1Bctrl4", "ring1b", "ctrl", "pair4_260430"),
    ("RING1B_260430_10_mut", "Ring1Bmut4", "ring1b", "mut", "pair4_260430"),
] + [(f"H3K27me3Early{g}{i}", f"H3K27me3Early{g}{i}", "me3_p12", g.lower(), "2023-08-15" if i <= 2 else "2024-12-06")
     for g in ("Ctrl", "Mut") for i in (1, 2, 3, 4)]


def log(m):
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), m, flush=True)


def keys(path, fwd=None):
    cols = ["ch", "left", "span"] + (["fwd_r1"] if fwd is not None else [])
    t = pq.read_table(path, columns=cols)
    ch = t.column("ch").to_numpy().astype(np.int64); left = t.column("left").to_numpy().astype(np.int64)
    span = t.column("span").to_numpy().astype(np.int64)
    k = (ch << 48) | (left << 16) | span
    if fwd is not None:
        k = k[t.column("fwd_r1").to_numpy() == fwd]
    return np.sort(k)


def identity():
    rows = []
    for half, full, *_ in PAIRS:
        h = keys(HALF + half + ".parquet")
        f1 = keys(FULL + full + ".parquet", fwd=1)
        fa = keys(FULL + full + ".parquet")
        rows.append(dict(half=half, full=full, n_half=len(h), n_full=len(fa), n_full_fwd1=len(f1),
                         half_keys_in_full=float(np.isin(h, fa).mean()),
                         half_equals_full_fwd1_multiset=bool(len(h) == len(f1) and np.array_equal(h, f1))))
        log(f"{half} vs {full}: {rows[-1]}")
    pd.DataFrame(rows).to_csv(f"{OUT}/full_vs_half_identity.tsv", sep="\t", index=False)


def count_full():
    os.makedirs(CNTF, exist_ok=True)
    cf.OUTD = CNTF
    cf.CELL, cf.PC = cf.load_cells()
    for half, full, *_ in PAIRS:
        lib, a, q, u = cf.count_lib((full, FULL + full + ".parquet"))
        log(f"full {lib} fragments {a} mapq30 {q} unique {u}")


def lib_table(d, qmap, dmap):
    d = d[d.cls > 0].copy()
    d["pcq"] = d.pc.map(qmap); d = d.dropna(subset=["pcq"])
    tot = d.n.sum()
    d = d[d.cls.isin([1, 6, 7])].copy()
    d["dist"] = d.db.map(dmap); d = d.dropna(subset=["dist"])
    d["cls2"] = np.where(d.cls == 1, "me3_only", "quiet")
    a = d.groupby(["cls2", "pcq", "dist"]).n.sum()
    return a, tot


def contrasts(source, qmap, dmap, pseudo, TT):
    rows = []
    for half, full, assay, g, unit in PAIRS:
        path = (f"{cf.OUTD if False else ''}")
        f = f"{CNTF}/{full}.parquet" if source == "full" else f"/data2/codex/work/scratch/opus_audit/rederive_me3_compartment/counts/{half}.parquet"
        a, tot = lib_table(decode(pd.read_parquet(f)), qmap, dmap)
        a = a.reset_index().assign(assay=assay, genotype=g, unit=unit, tot=tot, lib=half)
        rows.append(a)
    G = pd.concat(rows)
    G = G[G.n > 0]
    G["l"] = np.log2((G.n + pseudo) / G.tot)
    m = G.groupby(["assay", "unit", "genotype", "cls2", "pcq", "dist"]).l.mean().unstack("genotype").dropna()
    e = (m["mut"] - m["ctrl"]).unstack("cls2")
    d = (e["me3_only"] - e["quiet"]).dropna().reset_index(name="c")
    d["w"] = [TT.get(("me3_only", q, s), 0) for q, s in zip(d.pcq, d.dist)]
    d = d[d.w > 0]
    out = []
    for side, qs in (("A", (3, 4)), ("B", (0, 1)), ("all", (0, 1, 2, 3, 4))):
        x = d[d.pcq.isin(qs)]
        for (assay, unit), z in x.groupby(["assay", "unit"]):
            out.append(dict(source=source, assay=assay, unit=unit, side=side, value=np.average(z.c, weights=z.w)))
    return pd.DataFrame(out)


def main():
    log("identity"); identity()
    log("count full-pair parquets"); count_full()
    pcv = pc1_values(); terr = load_territory()
    q = pd.qcut(pd.Series(pcv), 5, labels=False).to_numpy()
    qmap = {i + 1: q[i] for i in range(len(pcv))}
    dmap = {2: "5-20kb", 3: "5-20kb", 4: "20-100kb", 5: "20-100kb", 6: "100-500kb", 7: "100-500kb", 8: ">500kb"}
    t = terr[terr.cls.isin([1, 6, 7])].copy()
    t["pcq"] = t.pc.map(qmap); t = t.dropna(subset=["pcq"]); t["dist"] = t.db.map(dmap); t = t.dropna(subset=["dist"])
    t["cls2"] = np.where(t.cls == 1, "me3_only", "quiet")
    TT = t.groupby(["cls2", "pcq", "dist"]).n.sum()
    R = pd.concat([contrasts(s, qmap, dmap, 0.5, TT) for s in ("half", "full")])
    W = R.pivot_table(index=["assay", "side", "unit"], columns="source", values="value")
    W["full_minus_half"] = W["full"] - W["half"]
    W.to_csv(f"{OUT}/full_vs_half_matched_opus_spec.tsv", sep="\t")
    print(W.round(4).to_string())
    print(R.groupby(["assay", "side", "source"]).value.agg(mean="mean", n_neg=lambda v: int((v < 0).sum()), n="size").round(4).to_string())
    log(f"max |full - half| per unit: {W.full_minus_half.abs().max():.4f}; beyond 0.03: {(W.full_minus_half.abs() > 0.03).sum()}/{len(W)}")


if __name__ == "__main__":
    main()
