# research/reviews/opus_audit/rederive_me3_compartment/extras.py
"""Post-freeze extras:
 1. part (a): per-pair values under the swapped 2025-04-01 pairing, and fragment counts per cell;
 2. O3 quiet-chromatin statements for adult H2AK119ub (quiet by PC1 quintile; quiet by distance x A/B),
    recomputed from the blind counts with Opus's quintile and distance definitions;
 3. the 184 bins that the blind labels call readable and Opus's npz calls unreadable: are they
    bins touching an assembly gap (mm10_gaps.bed)?"""
import time
import numpy as np, pandas as pd
from common import libraries, load_counts, pc1_values, HERE, LAB

OUT = f"{HERE}/results"


def log(m):
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), m, flush=True)


def part1():
    e = pd.read_csv(f"{OUT}/a_me3_up_vs_none_effects.tsv", sep="\t")
    x = e[e.definition == "bin_active3_up_vs_none"][["pairing", "unit", "up", "none", "up_minus_none"]]
    print(x.round(4).to_string(index=False))
    s = pd.read_csv(f"{OUT}/a_me3_cell_shares_by_library.tsv", sep="\t")
    s = s[s.definition == "bin_active3_up_vs_none"][["lib", "pair", "readable_total", "n_up", "n_none", "share_up", "share_none"]]
    print(s.to_string(index=False))


def part2():
    pcv = pc1_values()
    q = pd.qcut(pd.Series(pcv), 5, labels=False).to_numpy()
    qmap = {i + 1: q[i] for i in range(len(pcv))}
    dmap = {2: "5-20kb", 3: "5-20kb", 4: "20-100kb", 5: "20-100kb", 6: "100-500kb", 7: "100-500kb", 8: ">500kb"}
    libs = libraries()
    libs = libs[libs.assay == "ub_adult"]
    rows = []
    for _, r in libs.iterrows():
        d = load_counts(r.lib)
        d = d[d.cls > 0].copy()
        d["q"] = d.pc.map(qmap)
        d = d.dropna(subset=["q"])
        tot = d.n.sum()
        d = d[d.cls.isin([6, 7])]
        d["ds"] = d.db.map(dmap)
        d["ab"] = np.select([d.q >= 3, d.q <= 1], ["A", "B"], "mid")
        for key, grp in (("q", d.groupby("q").n.sum()), ("ds_ab", d.groupby(["ds", "ab"]).n.sum())):
            for k, v in grp.items():
                rows.append(dict(lib=r.lib, unit=r.unit, genotype=r.genotype, kind=key, stratum=str(k), l2=np.log2(v / tot)))
    t = pd.DataFrame(rows)
    m = t.groupby(["kind", "stratum", "unit", "genotype"]).l2.mean().unstack("genotype")
    eff = (m["mut"] - m["ctrl"]).rename("eff").reset_index()
    eff.to_csv(f"{OUT}/o3_quiet_strata_ub_adult_by_date.tsv", sep="\t", index=False)
    s = eff.groupby(["kind", "stratum"]).eff.agg(mean="mean", n_neg=lambda v: int((v < 0).sum()), n="size")
    print(s.round(3).to_string())


def part3():
    z = np.load(LAB)
    o = np.load("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz")
    gaps = pd.read_csv("/data2/rs_256/workdir/Func_annotation_v2/mm10_gaps.bed", sep="\t", header=None, usecols=[0, 1, 2])
    n_diff = n_gap = 0
    for i in range(1, 20):
        c = f"chr{i}"
        diff = (z[f"cls_std_{c}"] > 0) & (o[f"lab_{c}"] == 7)
        nb = diff.size
        g = gaps[gaps[0] == c]
        m = np.zeros(nb + 1, np.int32)
        s = np.clip(g[1].to_numpy() // 50, 0, nb); e = np.clip((g[2].to_numpy() - 1) // 50 + 1, 0, nb)
        np.add.at(m, s, 1); np.add.at(m, e, -1)
        touch = np.cumsum(m[:nb]) > 0
        n_diff += int(diff.sum()); n_gap += int((diff & touch).sum())
    log(f"bins readable in blind labels but unreadable in Opus npz: {n_diff}; of these touching mm10_gaps.bed: {n_gap}")


if __name__ == "__main__":
    log("part 1"); part1()
    log("part 2"); part2()
    log("part 3"); part3()
