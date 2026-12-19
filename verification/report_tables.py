# verification/report_tables.py
"""Recount selected claims from the downloaded laboratory and Astra results, with no server access.

Expected values are the rounded figures in FINDINGS.md and the linked correction reports.
This checks arithmetic from saved measurements and model outputs. It does not remap or refit.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, t

ROOT = Path(__file__).resolve().parents[1]
STUDIES = ROOT / "investigations"
AUDIT = ROOT / "reviews/final"
DNA = AUDIT / "coordinates"
HIC = ROOT / "reviews/audit_contacts"
RNA = STUDIES / "rna/tables"
CHROMS = [f"chr{i}" for i in range(1, 20)]


def read(path):
    return pd.read_table(path, low_memory=False)


def same(x, y, atol=1e-8):
    np.testing.assert_allclose(x, y, rtol=0, atol=atol, equal_nan=False)


def cells(group, hit):
    assert group.dtype == bool and hit.dtype == bool
    return (int((group & hit).sum()), int(group.sum()), int((~group & hit).sum()), int((~group).sum()))


def estimate(data, group, hit):
    """Uncorrected odds with 19 delete-chromosome estimates on the log scale."""
    assert set(data.chrom) == set(CHROMS)

    def odds(keep):
        a, n, b, m = cells(group[keep], hit[keep])
        return a * (m - b) / (b * (n - a))

    observed = odds(data.chrom.notna())
    leave = [odds(data.chrom != c) for c in CHROMS]
    se = np.std(np.log(leave)) * np.sqrt(18)
    return observed * np.exp(np.array([0, -1, 1]) * se * t.ppf(.975, 18))


def corrected_dna():
    changed = set()
    tested = {}
    for stage, source in [("P12", "assay_model"), ("adult", "counts")]:
        design = read(STUDIES / source / "results" / f"{stage}_samples.tsv")
        ids = design.sample_id
        assert ids.is_unique and design.condition.value_counts().to_dict() == {"mutant": 4, "control": 4}
        mut = design.condition.eq("mutant").to_numpy()
        for unit in ["peaks", "genes"]:
            name = f"{stage}_{unit}"
            sites = read(DNA / f"{name}.tsv.gz").set_index("row_id", verify_integrity=True)
            sites = sites.loc[sites.eligible].copy()
            assert (sites.zero_based_start == sites.start - int(unit == "peaks")).all()
            assert (sites.exclusive_end == sites.end + int(unit == "genes")).all()
            if name == "P12_peaks":
                assert (sites.exclusive_end - sites.zero_based_start == 401).all()
                assert sites.newly_testable.sum() == 22
            effects = read(DNA / f"{name}_effects.tsv.gz")
            assert set(effects.mark) == {"mc", "hmc", "modc"}
            counts = {k: sites[ids + "_" + k].to_numpy() for k in ["mc", "hmc", "modc", "total_c"]}
            depth = counts["total_c"]
            assert np.all(depth > 0) and np.all(counts["modc"] <= depth)
            assert np.all(counts["mc"] + counts["hmc"] <= counts["modc"])
            for mark, g in effects.groupby("mark"):
                g = g.set_index("row_id", verify_integrity=True)
                assert g.index.equals(sites.index)
                assert g.chrom.equals(sites.chrom) and g.Annotation.equals(sites.Annotation)
                assert g.zero_based_start.equals(sites.zero_based_start) and g.exclusive_end.equals(sites.exclusive_end)
                rates = 100 * counts[mark] / depth
                pp = rates[:, mut].mean(axis=1) - rates[:, ~mut].mean(axis=1)
                same(pp, g.effect)
                q = false_discovery_control(g.p)
                same(q, g.q)
                same(g.call, np.where(q < .05, np.sign(g.beta), 0))
                changed.update((stage, unit, i, mark) for i in g.index[g.archived & g.call.ne(g.original_call)])
            print(name, len(sites), "regions checked from all eight pools, three BH families")
            tested[name] = effects
    actual = read(DNA / "changed_calls.tsv")
    assert len(changed) == len(actual) == 11
    assert changed == set(actual[["stage", "unit", "row_id", "mark"]].itertuples(index=False, name=None))
    e = tested["P12_genes"].query("mark == 'mc'")
    assert ((e.call != 0).sum(), (e.call == -1).sum()) == (1179, 1074)
    p = tested["adult_peaks"]
    for mark, direction, expected, interval in [
            ("mc", 1, (4967, 16471, 2243, 19085), [3.24, 2.97, 3.54]),
            ("modc", 1, (5466, 16471, 2219, 19085), [3.78, 3.38, 4.22]),
            ("mc", -1, (784, 4941, 2420, 19085), [1.30, 1.12, 1.51]),
            ("modc", -1, (848, 4941, 2252, 19085), [1.55, 1.36, 1.76])]:
        k = "K119ub_Up" if direction == 1 else "K119ub_Down"
        a = p[(p.mark == mark) & p.Annotation.isin([k, "K119ub_Invariant"])]
        target = a.Annotation == k
        event = a.call == direction
        value = estimate(a, target, event)
        assert cells(target, event) == expected
        same(value.round(2), interval)
        print("Adult", k, mark, expected, "OR and interval", value.round(4))
        if direction == 1:
            pos, n, pos_ref, m = cells(target, a.effect > 1e-7)
            assert (pos, pos_ref) == ((10781, 8592) if mark == "mc" else (12134, 9126))
            if mark == "mc":
                counts = a.loc[target, "call"].value_counts()
                assert (counts[-1], counts[0]) == (1291, 10213)
                assert round(a.loc[target, "effect"].median(), 2) == 1.75

    genes = tested["adult_genes"].pivot(index="source_idx", columns="mark", values="call")
    x = read(DNA / "gene_equivalence.tsv.gz").set_index("source_idx", verify_integrity=True)
    joint = ((genes.mc == 1) & (genes.hmc == -1)).loc[x.index]
    assert joint.equals(x.new_joint) and joint.sum() == 5559
    j = x.loc[joint]
    assert (j.delta.abs() < 1).sum() == 3627
    qualifies = j[["inside_1", "above_1", "below_1"]] < .05
    assert qualifies.sum().tolist() == [179, 534, 9] and (~qualifies.any(axis=1)).sum() == 4837
    gst = read(DNA / "gst_genes.tsv.gz")
    # Symbols and left endpoints are insufficient for Gm28040 and Ptp4a1.
    duplicates = x[x.duplicated(["chrom", "start", "name"], keep=False)]
    assert set(duplicates.name) == {"Gm28040", "Ptp4a1"} and not gst.gene.isin(duplicates.name).any()
    local = gst.merge(x.reset_index(), left_on=["chrom", "start", "gene", "end"],
                      right_on=["chrom", "start", "name", "exclusive_end"],
                      how="left", validate="one_to_one", suffixes=["", "_dna"])
    assert (local.end == local.exclusive_end).all() and (local.n_local_clean > 0).all()
    assert (local.new_joint == local.new_joint_dna).all()
    assert cells(local.gain_local_new, local.new_joint) == (298, 574, 4397, 13989)
    odds = estimate(local, local.gain_local_new, local.new_joint)
    same(odds.round(2), [2.36, 1.93, 2.88])
    print("Changed calls", len(changed), "joint genes", len(j), "within one point supported", 179,
          "local GST", len(local), "OR and interval", odds.round(4))


def raw_exposure():
    for pairs, means, contrast in [(6, [-7.46, 7.36], [-14.82, -16.06, -13.58]),
                                    (3, [-7.26, 7.70], [-14.96, -16.34, -13.58])]:
        x = pd.read_parquet(STUDIES / f"masking/results/rematch_ub_{pairs}_windows.parquet")
        x = x.loc[x.scenario.eq("read_only")]
        assert x.lab_pos.all() and (x.weight > 0).all()
        assert not x.duplicated(["early", "adult", "test_sex", "site"]).any()
        key = ["early", "adult", "test_sex", "arm"]
        assert x.groupby(key).ngroups == 16
        same(x.groupby(key).weight.sum(), 1.)
        y = x.assign(amount=x.weight * x.total_adult, exposure=x.weight * x.lab_logFC)
        results = []
        for omit in ["none", *CHROMS]:
            z = y.loc[y.chrom != omit].groupby(key)[["weight", "amount", "exposure"]].sum()
            m = z[["amount", "exposure"]].div(z.weight, axis=0).groupby(level="arm").mean().loc[["KR", "Ac"]]
            if omit == "none":
                same(m.amount.round(2), means)
                same(m.exposure.round(3), [.754, .754] if pairs == 6 else [.815, .815])
            results.append(m.amount.iloc[0] - m.amount.iloc[1])
        half = np.sqrt(18) * np.std(results[1:]) * t.ppf(.975, 18)
        interval = results[0] + np.array([0, -half, half])
        same(interval.round(2), contrast)
        print(pairs, "H2AK119ub pairs, amount changes", means, "difference and interval", interval.round(4))


def histone_draft():
    loc = AUDIT / "histone"
    # The primary test used total retained library depth. TMM is a separate sensitivity.
    d = read(loc / "counts.tsv.gz")
    fit = read(loc / "tests.tsv.gz")
    pair = read(loc / "paired.tsv.gz")
    samples = read(loc / "libraries.tsv")
    names = samples.loc[samples.reference == "lab", "sample"]
    assert len(names) == 12 and names.is_unique
    d["enough"] = d[names].sum(axis=1) >= 24
    both = fit.merge(d[["dev_id", "region", "group", "state", "enough"]], on=["dev_id", "region"],
                     validate="many_to_one")
    assert len(both) == len(fit) == len(d) * 2 and both.eligible.equals(both.enough)
    for (method, region), data in both.groupby(["method", "region"]):
        keep = data.loc[data.eligible]
        same(false_discovery_control(keep.p), keep.q)
        if method != "none":
            continue
        k = keep.merge(pair, on=["dev_id", "group", "state"], validate="one_to_one")
        assert len(k) == len(keep)
        lost = (k.coefficient < 0) & (k.q < .05)
        up = (k.coefficient > 0) & (k.q < .05)
        dev = k.group == "dn"
        counts = cells(dev, lost)
        if region == "full":
            assert counts == (4078, 12963, 5559, 27307)
            assert cells(k.group == "up", up) == (5102, 12223, 7274, 28047)
            me = k.state == "me3_only"
            assert cells(dev[me], lost[me]) == (2340, 5759, 2559, 5850)
            assert (dev & lost & ~k.adult_any).sum() == 2790
        else:
            assert region == "summit" and counts == (1057, 12920, 2286, 27283)
            assert cells(k.group == "up", up) == (2455, 12212, 3648, 27991)
        print("Developmental losses", region, "adult decreases", counts)


def polycomb():
    loc = STUDIES / "polycomb/results"
    z = read(loc / "raw_adult_site_map30.tsv.gz")
    assert z.landmark.is_unique and len(z) == 9132
    x = z[z.primary]
    assert len(x) == 4752 and not x.epi_me3.any()
    assert x.epi_me3_mut.equals(x.new_site)
    assert ((x.FDR < .05) & (x.logFC > 0)).equals(x.gain)
    assert ((x.FDR < .05) & (x.logFC < 0)).equals(x.loss)
    assert (x.gain.sum(), x.loss.sum(), x.untested.sum(), x.gain_below.sum()) == (1897, 13, 82, 1685)
    assert cells(x.top, x.new_site) == (41, 694, 13, 4058)
    assert cells(x.top[x.held], x.new_site[x.held]) == (6, 115, 5, 730)
    assert (x.gain & x.new_site).sum() == 53
    mapped = read(loc / "endpoint_mask_sites.tsv.gz")
    assert (mapped.gain_below & (mapped.full_mut < 1)).sum() == 1678
    genes = read(loc / "residue_genes_initial_locations.tsv")
    assert genes.ensembl.is_unique and genes.landmark.is_unique
    changed = (genes.adult_genotype_q < .05) & (genes.adult_genotype_change < 0)
    active = genes.confirmed == "higher"
    assert changed.equals(genes.adult_genotype_down)
    assert cells(active, changed) == (35, 44, 213, 716)
    assert cells(active, genes.below) == (44, 44, 676, 716)
    assert (genes.gain & active).sum() == 21
    print("H3K27me3 counts and peak intersections", len(x), x.gain.sum(), x.new_site.sum(),
          (x.gain & x.new_site).sum(), "three-mark RNA counts", cells(active, changed))


def hic():
    full = read(HIC / "replacement/membership.tsv.gz")
    rows = read(AUDIT / "panel_recount.tsv")
    assert len(rows) == 110 and not rows.duplicated(["panel", "query", "target"]).any()
    by_assay = dict(tuple(full.groupby("assay")))
    for row in rows.itertuples(index=False):
        assay, label = row.query.rsplit("_", 1)
        x = by_assay[assay]
        assert x[[label, "hit_" + row.target]].notna().all().all()
        got = cells(x[label].astype(bool), x["hit_" + row.target].astype(bool))
        assert got == (row.hits, row.n, row.other_hits, row.others)
        a, n, b, m = got
        odds = np.log2((a + .5) * (m - b + .5) / ((b + .5) * (n - a + .5)))
        same(odds, row.log2OR)
        if row.query == "K119ub_up" and row.target == "A_cmpt":
            assert got == (12582, 16415, 20017, 24233) and round(odds, 3) == -.532
    loops = read(HIC / "loops/calls.tsv").set_index(["age", "rule"])
    for key, n, count in [("historical", 38053, 8354), ("finest", 38066, 7055), ("cluster", 38069, 8204)]:
        row = loops.loc[("adult", key)]
        assert row.n == n and row.up + row.down == count
    regions = read(STUDIES / "architecture/results/development_ratios.tsv")
    z = regions[regions.match == "mid"].set_index("assay").loc[["pc", "u10_near", "hmc", "mc"]]
    same(z.age_m / z.age_c, z.ratio)
    same(z[["ratio", "lib_lo", "lib_hi"]].round(3),
         [[1.069, .944, 1.199], [.774, .619, .951], [.715, .680, .753], [.637, .578, .701]])
    print("Hi-C", len(rows), "overlap estimates, three loop rules, four developmental ratios")


def expression():
    names = ["Tet1", "Tet2", "Tet3", "Dnmt1", "Dnmt3a"]
    lab = read(RNA / "adult_genes.tsv").set_index("gene_symbol")
    assert not set(lab.index).intersection({"Dnmt1", "Dnmt3a", "Dnmt3b"})
    same(lab.loc[names[:3], ["log2FoldChange", "padj"]].round(3),
         [[.146, .150], [.053, .793], [.005, .986]])
    adult = read(RNA / "salmon_adult_adjusted_genes.tsv").set_index("gene_symbol").loc[names]
    same(adult[["log2FoldChange", "ci95_low_log2", "ci95_high_log2"]].round(3),
         [[.129, -.070, .327], [.030, -.136, .197], [.001, -.135, .137],
          [.316, .150, .482], [.153, -.019, .325]])
    same(adult.padj.round(3), [.609, .934, .998, .004, .378])
    assert round(adult.loc["Dnmt1", "padj"], 4) == .0039
    early = read(RNA / "salmon_p12_adjusted_genes.tsv").set_index("gene_symbol").loc["Dnmt1"]
    assert round(early.log2FoldChange, 3) == .361 and round(early.padj, 4) == .0038
    joint = [read(RNA / f"salmon_joint_adjusted_{k}.tsv").set_index("gene_id", verify_integrity=True)
             for k in ["adult_genotype", "early_genotype", "genotype_age_interaction"]]
    a, b, test = joint
    selected = test.index[test.padj < .05]
    assert test.padj.notna().sum() == 17692 and len(selected) == 398
    u, v, w = [j.loc[selected, "log2FoldChange"] for j in joint]
    same(u - v, w)
    assert (abs(v) > abs(u)).sum() == 119 and (u * v < 0).sum() == 212
    equal = read(AUDIT / "rna/equal_n.tsv")
    assert not equal.duplicated(["id", "model", "scope", "criterion"]).any()
    assert (equal.up + equal.down == equal.n).all()
    for scope, criterion, expected in [
            ("standard", "q_only", (1099, 884, 1091, 0)), ("standard", "q_and_1.5_fold", (567, 565, 650, 20)),
            ("standard", "test_1.5_fold", (79, 104, 142, 21)), ("common", "q_only", (766, 751, 942, 19))]:
        z = equal[(equal.scope == scope) & (equal.criterion == criterion) & (equal.model == "adjusted")]
        n = z.loc[z.id == "early", "n"].item()
        subset = z.loc[z.id.str.startswith("adult_")]
        assert len(subset) == 21 and subset.per_group.eq(5).all()
        assert (n, subset.n.min(), subset.n.max(), (subset.n > n).sum()) == expected
    rel = read(STUDIES / "long_genes/results/relative_effects.tsv.gz")
    s = rel[(rel.kind == "main") & (rel.cut == 10) & (rel.offset == .5)
            & (rel.target == "share") & (rel.metric == "intron_minus_junction")].set_index("control")
    same(s.loc[["none", "external"], ["n", "delta", "lo", "hi"]].round(3),
         [[1219, .057, .026, .088], [1218, .032, .019, .046]])
    print("RNA transcript values, intervals and q, 398 interaction calls, all 21 subsets and long-gene slopes")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    corrected_dna()
    raw_exposure()
    histone_draft()
    polycomb()
    hic()
    expression()
    print("PASS selected report values and table relationships")
