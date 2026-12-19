# reviews/paper_supplement/recount.py
"""Trace S1F and compare tested P12 units using two orders of P13 masking."""
import hashlib
import os
from pathlib import Path
import subprocess
import sys

import bioframe as bf
import numpy as np
import pandas as pd

paper, overlap, out = map(Path, sys.argv[1:])
s1 = paper / "Supplementary/S1_data_quality_compartments"
study = overlap / "runs/261105_P13_HM_in_cmpt"
ref = paper / "reference"
peaks = ref / "peaks/consensus"
scratch = Path(os.environ["TMPDIR"])
binary = Path(os.environ["MARINER"]) / "bin/bedtools"
print(sys.version, np.__version__, pd.__version__, bf.__version__,
      subprocess.check_output([binary, "--version"], text=True))
chroms = [f"chr{i}" for i in range(1, 20)]
cols = ["chrom", "start", "end"]
manifest = {}
weights = np.random.default_rng(8322).multinomial(19, np.ones(19)/19, 10000)


def source(path):
    manifest[path] = hashlib.sha256(path.read_bytes()).hexdigest()
    return path


def save(df, name):
    df.to_csv(out / name, sep="\t", index=False)


def coords(x):
    return set(x[cols].itertuples(index=False, name=None))


def bed(path):
    df = pd.read_table(source(path), header=None, usecols=[0, 1, 2], names=cols)
    x = df[df.chrom.isin(chroms)].reset_index(drop=True)
    assert x.end.gt(x.start).all() and x.start.ge(0).all()
    return x


def hit(x, target):
    a = bf.count_overlaps(x[cols], target[cols])
    assert np.array_equal(a[cols].to_numpy(), x[cols].to_numpy())
    return a["count"].to_numpy() > 0


def checked_hit(x, target):
    # Keep the independent BEDTools test separate from bioframe.
    a, b = scratch / "rows.bed", scratch / "target.bed"
    x[cols].assign(idx=np.arange(len(x))).to_csv(a, sep="\t", header=False, index=False)
    target[cols].to_csv(b, sep="\t", header=False, index=False)
    data = subprocess.check_output([binary, "intersect", "-a", a, "-b", b, "-c"], text=True)
    counts = np.array([list(map(int, row.split("\t")[-2:])) for row in data.splitlines()])
    np.testing.assert_array_equal(counts[:, 0], np.arange(len(x)))
    y = hit(x, target)
    np.testing.assert_array_equal(y, counts[:, 1] > 0)
    return y


mask = bed(ref / "masks/mm10_permutation_mask.bed")


def clean(x):
    return x.loc[~hit(x, mask)].reset_index(drop=True)


def staged(name):
    return bed(study / "beds" / (name + ".bed"))


def targets():
    x = pd.read_table(source(ref / "homer/P13_compartments.txt"),
                      usecols=[1, 2, 3, 19, 20, 21, 22, 23, 24, 25, 27])
    x = x.rename(columns={"seqnames": "chrom", "p.adj": "q"})
    x = x[x.chrom.isin(chroms)].reset_index(drop=True)
    wt, ko = [[c for c in x if f"/{g}_M" in c] for g in ["ctrl", "mut"]]
    assert len(wt) == len(ko) == 3 and not x.isna().any().any()
    assert x.end.sub(x.start).eq(25000).all() and len(coords(x)) == len(x)
    ctrl = x[wt].mean(axis=1)
    np.testing.assert_allclose(x[ko].mean(axis=1) - ctrl, x.Difference, atol=1e-8)
    rows = {"PC1_down_P13": (x.Difference < 0) & (x.q < .05),
            "PC1_up_P13": (x.Difference > 0) & (x.q < .05),
            "B_cmpt_P13": ctrl < 0, "A_cmpt_P13": ctrl > 0}
    keep = ~hit(x, mask)
    old, new, checks = {}, {}, []
    for key, q in rows.items():
        raw = staged(key)
        assert coords(bf.merge(x.loc[q, cols])) == coords(raw)
        old[key] = clean(raw)
        new[key] = x.loc[q & keep, cols]
        y = hit(x, old[key])
        assert np.all(~y | (q & keep))
        checks.append(dict(target=key, total=q.sum(), clean_bins=(q & keep).sum(),
                           clean_after_merge=y.sum(), extra_loss=(q & keep & ~y).sum(),
                           merged=len(raw), retained_merged=len(old[key])))
    print(pd.DataFrame(checks).to_string(index=False))
    save(pd.DataFrame(checks), "mask.tsv")
    return old, new, x.loc[keep, cols]


def cap(x, shift):
    # Peak_Start/End are the annotated full interval, start/end its summit.
    # shift=0 reproduces the staged BED arithmetic. shift=1 restores the first base.
    s = x.Peak_Start - shift
    e = x.Peak_End
    broad = e - s > 10000
    ok = (x.start >= x.Peak_Start) & (x.end <= e)
    center = np.where(ok, (x.start + x.end)//2 - shift, (s + e)//2)
    y = pd.DataFrame(dict(chrom=x.Peak_Chr, start=np.where(broad, center-5000, s),
                          end=np.where(broad, center+5000, e),
                          up=x.FDR.lt(.05) & x.Fold.gt(0), down=x.FDR.lt(.05) & x.Fold.lt(0)))
    assert (y.end > y.start).all() and len(y) == len(coords(y))
    return y


def tested(mk, long):
    path = source(ref / "diffbind/fullpeak_diffbind" / f"P12_{long}_annotated.xlsx")
    x = pd.read_parquet(scratch / (manifest[path] + ".parquet"))
    x = x[x.Peak_Chr.isin(chroms)].reset_index(drop=True)
    assert (x.Peak_Chr == x.seqnames).all() and not x.isna().any().any()
    assert (x.end - x.start + 1 == x.width).all()
    assert not x.duplicated(["Peak_Chr", "Peak_Start", "Peak_End"]).any()
    assert ((x.Conc_mut - x.Conc_ctrl) * x.Fold > 0)[x.FDR < .05].all()
    archived = cap(x, 0)
    for sign in ["up", "down"]:
        base = peaks / "P12_DPA/fullpeak_summits"
        a = bed(base / f"P12_{long}_fullpeak_{sign}.bed")
        b = bed(base / f"P12_{long}_summit_{sign}.bed")
        chosen = x[archived[sign]]
        tuples = set(chosen[["Peak_Chr","Peak_Start","Peak_End","start","end"]].itertuples(index=False, name=None))
        assert (a.chrom == b.chrom).all()
        assert len(a) == len(tuples) and tuples == set(zip(a.chrom,a.start,a.end,b.start,b.end))
        assert coords(archived[archived[sign]]) == coords(staged(f"{mk}_{sign}"))
    uncapped = archived.assign(start=x.Peak_Start, end=x.Peak_End)
    return clean(archived), clean(cap(x, 1)), clean(uncapped)


def summarize(u, q, y):
    d = u[cols].copy()
    d["case"] = q.astype(int)
    d["other"] = (~q).astype(int)
    d["hits"] = (q & y).astype(int)
    d["alt"] = (~q & y).astype(int)
    cc = ["hits", "case", "alt", "other"]
    z = d.groupby("chrom")[cc].sum().reindex(chroms, fill_value=0).to_numpy()
    a, n, c, m = z.sum(axis=0)
    def odds(a, n, c, m):
        return np.log2(((a + .5) * (m - c + .5)) / ((n - a + .5) * (c + .5)))
    lo, hi = np.quantile(odds(*(weights @ z).T), [.025, .975])
    # Match the existing adult review's chromosome and within-chromosome width deciles.
    d["width"] = d.end - d.start
    d["stratum"] = d.groupby("chrom").width.transform(
        lambda w: pd.qcut(w, 10, labels=False, duplicates="drop"))
    strata = d.groupby(["chrom", "stratum"], as_index=False)[cc].sum()
    strata = strata[(strata.case > 0) & (strata.other > 0)].copy()
    strata["expected"] = strata.case * strata.alt / strata.other
    mat = strata.groupby("chrom")[["hits","case","expected"]].sum().reindex(chroms, fill_value=0).to_numpy()
    h, k, e = mat.sum(axis=0)
    assert k > 0 and e > 0 and h > 0
    # Rare events can be absent in a whole chromosome bootstrap. Use an empirical
    # order statistic of the nonnegative ratio before applying the logarithm.
    boot = weights @ mat
    assert (boot[:,2] > 0).all()
    lower, upper = np.quantile(boot[:,0]/boot[:,2], [.025, .975])
    return dict(hits=a, n=n, other_hits=c, other_n=m, pct=100*a/n, other_pct=100*c/m,
                log2OR=odds(a,n,c,m), lo=lo, hi=hi, matched_hits=int(h), matched_n=int(k),
                matched_expected=e, matched_log2ratio=np.log2(h/e),
                matched_lower_ratio=lower, matched_upper_ratio=upper)


def main():
    old, new, measured = targets()
    tab = pd.read_csv(source(study / "P13_HM_in_cmpt_fullpeak/P13_HM_in_cmpt_fullpeak_combined_results.csv"))
    original = tab.set_index(["QuerySet", "TargetSet"], verify_integrity=True)
    support, estimates, full = [], [], []
    for mk, long in [("K27ac","H3K27ac"), ("K27me3","H3K27me3"), ("K119ub","H2AK119ub"), ("DEG","RNA")]:
        if mk == "DEG":
            consensus = clean(staged("DEG_all"))
            u = consensus.copy()
            for sign in ["up", "down"]:
                keys = coords(clean(staged(f"DEG_{sign}")))
                u[sign] = [row in keys for row in u[cols].itertuples(index=False, name=None)]
                assert u[sign].sum() == len(keys)
            arch = u.copy()
            uncapped = u.copy()
        else:
            raw = staged(mk + "_consensus")
            assert coords(raw) == coords(bed(peaks / "P12" / f"P12_{mk}_consensus.bed"))
            consensus = clean(raw)
            arch, u, uncapped = tested(mk, long)
        assert not (u.up & u.down).any()
        assert len(coords(consensus)) == len(consensus)
        print(mk, "old universe", len(consensus), "tested", len(u))
        members = u.assign(assay=mk)
        members["measured"] = checked_hit(u, measured)
        for target in old:
            members[target] = checked_hit(u, new[target])
            members["prior_" + target] = checked_hit(u, old[target])
        full.append(members)
        for sign in ["up","down"]:
            name = mk + "_" + sign
            query = clean(staged(name))
            assert len(query) == len(coords(query))
            assert coords(arch[arch[sign]]) == coords(query)
            misses = (~hit(query, consensus)).sum()
            exact = len(coords(query) & coords(consensus))
            full_query = uncapped[uncapped[sign]]
            support.append(dict(query=name, archived_n=len(query), archived_total=len(consensus),
                                any_miss=misses, exact_matches=exact, exact_absent=len(query)-exact,
                                tested_n=u[sign].sum(), tested_total=len(u),
                                tested_intervals_also_in_archive=len(coords(arch) & coords(consensus)),
                                uncapped_n=len(full_query), uncapped_total=len(uncapped),
                                uncapped_exact_matches=len(coords(full_query) & coords(consensus)),
                                uncapped_tested_in_archive=len(coords(uncapped) & coords(consensus))))
            for target in old:
                obs = original.loc[(name, target)]
                assert obs.n_query == len(query) and obs.n_universe == len(consensus)
                assert obs.observed == hit(query, old[target]).sum()
                assert obs.n_target_in_universe == hit(consensus, old[target]).sum()
                for spec in ["same_geometry", "same_targets", "bin_mask", "measured"]:
                    if spec == "same_geometry":
                        units = arch
                        flag = hit(arch, old[target])
                    else:
                        units = members
                        if spec == "measured":
                            units = members[members.measured]
                        flag = units["prior_"+target if spec=="same_targets" else target].to_numpy()
                    v = summarize(units, units[sign].to_numpy(), flag)
                    estimates.append(dict(query=name, target=target, spec=spec,
                                          archived_hits=int(obs.observed), archived_n=int(obs.n_query),
                                          archived_log2OR=obs.log2OR, archived_padj=obs.padj, **v))
    d = pd.DataFrame(estimates)
    d["changed_sign"] = np.sign(d.log2OR) != np.sign(d.archived_log2OR)
    assert len(d) == 128 and not d.duplicated(["query","target","spec"]).any()
    assert np.isfinite(d.select_dtypes("number")).all().all()
    save(pd.DataFrame(support), "support.tsv")
    save(d, "variants.tsv")
    final = d[d.spec == "bin_mask"]
    save(final, "estimates.tsv")
    print(pd.DataFrame(support).to_string(index=False))
    print(final[["query", "target", "archived_log2OR", "hits","n", "other_hits","other_n",
                 "log2OR","lo","hi","matched_log2ratio","changed_sign"]].round(4).to_string(index=False))
    pd.concat(full, ignore_index=True).to_csv(out / "membership.tsv.gz", sep="\t", index=False,
                                               compression={"method":"gzip", "mtime":0})
    for p in [overlap/"label_shuffle.R",overlap/"regioneReloaded.R",
              study/"run_261105_P13_HM_in_cmpt.R",study/"prep_inputs.py",study/"stage_degs.py",
              overlap/"runs/260720_Fig1_HM_in_structure/build_beds_P13.py",
              s1/"stage_s1_data.py",s1/"S1_compute.ipynb",s1/"S1_plot.ipynb",s1/"README.md",
              s1/"panels/S1_overlap_cmpt_P13.svg",s1/"results/S1_overlap_cmpt_P13.csv",
              s1.parent/"SUPP_FIGURE_MAP.md",s1.parent/"S6_extended_insulation_upIR/s6_upIR_overlap.py",
              paper/"Figure6_strong_cPcG/scripts/hox_replicate_stats.py"]:
        source(p)
    save(pd.DataFrame(manifest.items(),columns=["path","sha256"]), "inputs.tsv")


if __name__ == "__main__":
    main()
