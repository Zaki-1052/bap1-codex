# paper/geometry.py
"""Assess the effect of using the paper's actual workbooks and of removing the 10 kb peak cap."""
from pathlib import Path
from argparse import ArgumentParser

import bioframe as bf
import numpy as np
import pandas as pd

from read_sources import CHROMS, MARKS, HERE, identity

BED = ["chrom", "start", "end"]
F1 = "Figure1_domain_remodeling"
F2 = "Figure2_active_cis_loops"
REVIEW = HERE.parent / "reviews/audit_contacts"
BOOT = np.random.default_rng(8322).multinomial(19, np.repeat(1/19, 19), size=10000)


def read_targets(paper, out):
    src = {}
    def file(rel):
        f = paper / rel
        src[f] = identity(f)
        return f
    mask = pd.read_table(file("reference/masks/mm10_permutation_mask.bed"), header=None, usecols=[0, 1, 2], names=BED)
    mask = mask.loc[mask.chrom.isin(CHROMS)].reset_index(drop=True)
    # Use 25 kb bins before any merging. Keep the original PC1 assay's adjusted P values.
    bins = pd.read_table(file("reference/homer/adult_compartments.txt"),
                         usecols=[1, 2, 3, 19, 20, 21, 22, 23, 24, 25, 27])
    bins = bins.rename(columns={"seqnames": "chrom"})
    c = [k for k in bins if "/ctrl_M" in k]
    m = [k for k in bins if "/mut_M" in k]
    bins = bins.loc[bins.chrom.isin(CHROMS)].reset_index(drop=True)
    assert len(c) == len(m) == 3 and not bins[c+m].isna().any().any()
    ctrl = bins[c].mean(axis=1)
    mut = bins[m].mean(axis=1)
    np.testing.assert_allclose(mut-ctrl, bins.Difference, atol=1e-8)
    good = ~hits(bins, mask)
    labels = {"A_cmpt": ctrl > 0, "B_cmpt": ctrl < 0,
              "PC1_up": (bins["p.adj"] < .05) & (bins.Difference > 0),
              "PC1_down": (bins["p.adj"] < .05) & (bins.Difference < 0)}
    targets = {key: bins.loc[good & flag, BED] for key, flag in labels.items()}
    assert [len(z) for z in targets.values()] == [43949, 50482, 19676, 27112]
    t = pd.read_csv(file(f"{F1}/results/LIVE_tad_inclusion_volcano.csv")).rename(columns={"seqnames": "chrom"})
    assert len(t) == 4709 and (t.category.ne("invariant") == ((t["p.adj"] < .05) & (t.Difference.abs() >= .1))).all()
    assert (t.category.eq("up") == ((t["p.adj"] < .05) & (t.Difference >= .1))).all()
    for k in ["up", "down"]:
        targets["TAD_" + k] = t.loc[t.category == k, BED]
    loops = pd.read_csv(file(f"{F2}/results/F2A_loop_volcano.csv"))
    assert len(loops) == 38053 and (loops.chr1 == loops.chr2).all()
    assert ((loops.FDR < .05) == loops.significant).all()
    arms = pd.concat([loops[["chr"+k, "start"+k, "end"+k, "logFC", "significant"]]
                      .set_axis(BED + ["logFC", "sig"], axis=1) for k in ["1", "2"]], ignore_index=True)
    kept = arms.loc[~hits(arms, mask)]
    for group, include in [("up", kept.sig & (kept.logFC > 0)), ("down", kept.sig & (kept.logFC < 0)),
                           ("invariant", ~kept.sig)]:
        targets["loops_" + group] = kept.loc[include, BED].drop_duplicates()
    pd.DataFrame(src.values()).to_csv(out/"target_inputs.tsv", sep="\t", index=False)
    archive = pd.concat([df.assign(target=k) for k, df in targets.items()] + [mask.assign(target="mask")])
    archive.to_parquet(out / "paper_targets.parquet", index=False)
    for f, row in src.items():
        assert identity(f) == row


def hits(a, b):
    return bf.count_overlaps(a[BED].reset_index(drop=True), b[BED].reset_index(drop=True))["count"].to_numpy() > 0


def shapes(d):
    # The first start/end fields describe the supplied summit interval. Some span more than 401 bp.
    suite = d[["Peak_Chr", "Peak_Start", "Peak_End", "sign"]].set_axis(BED + ["label"], axis=1).copy()
    summit = d[["seqnames", "start", "end", "sign"]].set_axis(BED + ["label"], axis=1).copy()
    assert suite.chrom.isin(CHROMS).all() and (summit.chrom == suite.chrom).all()
    # The extra records in the unabridged test family lack summit coordinates.
    present = summit.start.notna() & summit.end.notna()
    summit.loc[present, "start"] -= 1
    suite.start -= 1
    center = ((summit.start + summit.end - 1)//2).where(
        present & (suite.start <= summit.start) & (suite.end >= summit.end), (suite.start + suite.end)//2)
    cap = suite.copy()
    long = suite.end - suite.start > 10000
    cap.loc[long, "start"] = center[long].astype(int) - 5000
    cap.loc[long, "end"] = center[long].astype(int) + 5000
    assert ((cap.end - cap.start) <= 10000).all()
    yield "cap", cap
    yield "full", suite
    if present.all():
        assert (summit.end - summit.start == d.width).all()
        assert (d.width >= 401).all()
        yield "summit", summit.astype({"start": int, "end": int})


def counts(z, lab, active):
    group = z.label.to_numpy() == lab
    rates = pd.DataFrame({"chrom": z.chrom.to_numpy(), "x": group & active, "n": group,
                          "y": ~group & active, "m": ~group})
    sums = rates.groupby("chrom").sum().loc[CHROMS].to_numpy()
    a, n, b, m = sums.sum(axis=0)

    def calc(a, n, b, m):
        return np.log2(((a+.5) * (m-b+.5)) / ((b+.5) * (n-a+.5)))
    lo, hi = np.quantile(calc(*(BOOT @ sums).T), [.025, .975])
    return dict(hits=a, n=n, other_hits=b, others=m, pct=100*a/n, other_pct=100*b/m,
                log2OR=calc(a, n, b, m), lo=lo, hi=hi)


def calculate(out):
    targets = {k: z[BED] for k, z in pd.read_parquet(out/"paper_targets.parquet").groupby("target")}
    mask = targets.pop("mask")
    missing = pd.read_table(out/"membership_differences.tsv")
    assert (missing._merge == "right_only").all() and missing.Summit_Start.isna().all()
    more = missing[["assay", "Peak_Chr", "Peak_Start", "Peak_End", "sign_lab"]].rename(columns={"sign_lab": "sign"})
    all_values = []
    sizes = []
    for assay in MARKS:
        d = pd.read_parquet(out/f"{assay}.parquet")
        lengths = d.end - d.start + 1
        s = d.groupby(["seqnames", "start", "end"]).sign
        sizes.append(dict(assay=assay, n=len(d), min_width=lengths.min(), max_width=lengths.max(),
                          wider=(lengths > 401).sum(), unique_summits=s.ngroups,
                          multiple_labels=(s.nunique() > 1).sum()))
        add = more.loc[more.assay == assay].copy()
        add["seqnames"] = add.Peak_Chr
        for source, all_rows in [("paper", d), ("all_tests", pd.concat([d, add], ignore_index=True))]:
            for shape, z in shapes(all_rows):
                clean = z.loc[~hits(z, mask)].reset_index(drop=True)
                duplicates = clean.duplicated(BED, keep=False).sum()
                for name, target in targets.items():
                    active = hits(clean, target)
                    for lab, suffix in [(1, "up"), (-1, "down")]:
                        val = counts(clean, lab, active)
                        all_values.append(dict(source=source, shape=shape, query=assay+"_"+suffix, target=name,
                                               duplicated_geometry=duplicates, **val))
    pd.DataFrame(sizes).to_csv(out/"summit_widths.tsv", sep="\t", index=False)
    result = pd.DataFrame(all_values)
    base = result.query("source=='all_tests' and shape=='cap'")
    prior = pd.read_table(REVIEW/"replacement/estimates.tsv")
    paired = prior.merge(base, on=["query", "target"], suffixes=("_first", ""), validate="1:1")
    assert len(paired) == len(base) == 72 and len(result) == 360
    for a, b in [("hits", "hits_first"), ("n", "n_first"), ("other_hits", "comparison_hits"),
                 ("others", "comparison_n"), ("log2OR", "log2OR_first"), ("lo", "lo_first"), ("hi", "hi_first")]:
        np.testing.assert_allclose(paired[a], paired[b], atol=1e-10, rtol=0)
    result.to_csv(out/"peak_geometry.tsv", sep="\t", index=False, float_format="%.10g")
    wide = result.pivot(index=["query", "target"], columns=["source", "shape"], values="log2OR")
    reference = wide[("all_tests", "cap")]
    print("Agreement with original checks, all 72 odds and intervals", flush=True)
    for key in wide:
        print(key, "maximum absolute change", np.max(abs(wide[key] - reference)), "changes in sign",
              (np.sign(wide[key]) != np.sign(reference)).sum())
    print(result[(result["query"].eq("K119ub_up") & result.target.eq("A_cmpt")) |
                 (result["query"].eq("K27ac_up") & result.target.eq("loops_up"))].to_string(index=False))
    print(result.groupby(["source", "shape", "query"]).duplicated_geometry.max().unstack())


if __name__ == "__main__":
    p = ArgumentParser()
    p.add_argument("--paper", type=Path, default=Path("/data2/rs_256/hic/cool/paper"))
    p.add_argument("--out", type=Path, default=HERE/"evidence")
    p.add_argument("--prepare", action="store_true", help="Read raw local paper files to reconstruct the target table.")
    args = p.parse_args()
    if args.prepare:
        read_targets(args.paper, args.out)
    calculate(args.out)
