#!/usr/bin/env python
# research/investigations/perturbation_rna/continuous_chromatin.py
"""Test continuous external RNA perturbation effects against same-gene Bap1 chromatin responses."""
from pathlib import Path
import argparse
import itertools
import sys

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"
LAB = HERE.parent / "long_genes"
sys.path.insert(0, str(LAB))
from evidence import coords, profiles, interact
from balance_split import train_columns

PANELS = ("brd4", "etv1", "top1_2b")
OUTCOMES = ("ac", "enh", "gene", "enh_gene", "PC1", "ub", "mc", "hmc", "total", "share", "exons")
EXTERNAL_CONTEXT = (
    "log_length", "density_log", "normal_ex", "P14_ex", "P7_ex",
    "adult_GC_defined_specificity", "P14_GC_defined_specificity", "P7_GC_defined_specificity",
    "P7_diff2_vs_GCP_logFC", "P14_defined_vs_diff2_logFC", "adult_vs_P14_defined_logFC",
    "d8_enh", "d14_enh", "d8_gene", "d14_gene", "d4_signal", "d8_signal", "d14_signal",
    "wt_brd_signal", "enh_touch", "brd4_start", "etv1_start", "top1_start", "etv1_body_start", "top1_body_start",
    "normalTRAP_start", "normalTRAP_exon",
)
SPLIT_BASE = ("enh", "gene", "PC1", "ac", "atac", "ub", "exons", "mc", "hmc")
RNG = np.random.default_rng(256019)
NULL = 2000
ROTATIONS = 24


def common_population(raw=False):
    parent = pd.read_table(LAB / "results/lab100_genes.tsv.gz")
    source = pd.read_table(OUT / "coverage_cross_assay_common.tsv.gz")
    fields = ["gid", "chrom", "start", "end", "brd4_exon", "etv1_exon", "top1_2b_exon",
              "etv1_lfc_full_body_pc1_median_centered", "top1_2b_lfc_full_body_pc1_median_centered",
              "brd4_baseline", "etv1_ctrl_exon_union", "top1_2b_ctrl_exon_union", "normalTRAP_baseline",
              "normalTRAP_exon"]
    frame = parent.loc[parent.main].merge(source[fields], on=["gid", "chrom", "start", "end"],
                                          validate="one_to_one")
    assert parent.gid.is_unique and source.gid.is_unique
    assert len(frame) == parent.loc[parent.main, "gid"].isin(source.gid).sum()
    for panel, name in [("etv1", "coverage_etv1_vs_ctrl_1.tsv.gz"), ("top1", "coverage_top1_2b_vs_ctrl_2.tsv.gz")]:
        body = pd.read_table(OUT / name, usecols=["gene_id_unversioned", "ctrl_full_body"])
        body = body.set_index("gene_id_unversioned").ctrl_full_body
        assert body.index.is_unique and frame.gid.isin(body.index).all()
        frame[panel + "_ctrl_body"] = frame.gid.map(body)
    if raw:
        fields={"brd4_exon":"brd4_baseline", "etv1_exon":"etv1_ctrl_exon_union", "top1_2b_exon":"top1_2b_ctrl_exon_union",
                "etv1_lfc_full_body_pc1_median_centered":"etv1_ctrl_body",
                "top1_2b_lfc_full_body_pc1_median_centered":"top1_ctrl_body"}
        for panel,label,folder in [("brd4","brd4_exon","public_de"),("etv1","etv1_exon","public_de"),
                    ("top1_2b","top1_2b_exon","public_de"),("etv1","etv1_lfc_full_body_pc1_median_centered","public_de_body"),
                    ("top1_2b","top1_2b_lfc_full_body_pc1_median_centered","public_de_body")]:
            values=pd.read_table(OUT/folder/f"{panel}_effects.tsv.gz",usecols=["gene_id","logFC","control_CPM"])
            values["gid"]=values.gene_id.str.split(".").str[0]
            baseline=fields[label]
            frame=frame.rename(columns={label:label+"_pooled",baseline:baseline+"_pooled"})
            frame=frame.merge(values[["gid","logFC","control_CPM"]].rename(columns={"logFC":label,"control_CPM":baseline}),
                              on="gid",how="left",validate="one_to_one")
    for panel, field in [("brd4", "brd4_baseline"), ("etv1", "etv1_ctrl_exon_union"),
                         ("top1", "top1_2b_ctrl_exon_union"), ("normalTRAP", "normalTRAP_baseline"),
                         ("etv1_body", "etv1_ctrl_body"), ("top1_body", "top1_ctrl_body")]:
        frame[panel + "_start"] = np.log2(frame[field] + 1)
    frame["density_log"] = np.log2(frame.density + 1)
    frame["selected"] = frame.gid.isin(pd.read_table(OUT / "published_gene_sets_verified.tsv").gid)
    # Remove every originally selected RNA perturbation gene in one sensitivity population.
    required = list(EXTERNAL_CONTEXT) + ["brd4_exon", "etv1_exon", "top1_2b_exon",
        "etv1_lfc_full_body_pc1_median_centered", "top1_2b_lfc_full_body_pc1_median_centered",
        "adult_RNA", "p12_RNA"] + [f"{age}_{outcome}_diff" for age in ("early", "adult") for outcome in OUTCOMES]
    measured = frame[["brd4_baseline", "etv1_ctrl_exon_union", "top1_2b_ctrl_exon_union", "normalTRAP_baseline"]].ge(1).all(axis=1)
    if raw:
        required += [label+"_pooled" for label in fields]
        measured &= frame[["etv1_ctrl_body", "top1_ctrl_body", "brd4_baseline_pooled",
                           "etv1_ctrl_exon_union_pooled","top1_2b_ctrl_exon_union_pooled"]].ge(1).all(axis=1)
    complete = frame[required].notna().all(axis=1) & np.isfinite(frame[required].to_numpy(dtype=float)).all(axis=1)
    populations = pd.DataFrame({"population": ["parent_main", "coordinate_join", "external_signal_ge1", "complete", "outside_selected"],
        "n": [int(parent.main.sum()), len(frame), int(measured.sum()), int((measured & complete).sum()),
              int((measured & complete & ~frame.selected).sum())]})
    suffix="_raw" if raw else ""
    populations.to_csv(OUT / ("continuous_chromatin_population"+suffix+".tsv"), sep="\t", index=False)
    frame = frame.loc[measured & complete].reset_index(drop=True)
    assert frame.gid.is_unique and frame.chrom.nunique() == 19
    return parent, frame


def external_effects(frame, feature):
    fields = ["brd4_exon", "etv1_exon", "top1_2b_exon"] if feature.endswith("exons") else [
        "brd4_exon", "etv1_lfc_full_body_pc1_median_centered", "top1_2b_lfc_full_body_pc1_median_centered"]
    if feature.startswith("pooled_"):
        fields=[name+"_pooled" for name in fields]
    return frame[fields].rename(columns=dict(zip(fields, PANELS))).astype(float)


def projection(design):
    x = design.to_numpy(dtype=float)
    # Center and scale nonconstant covariates before SVD, and include an intercept.
    rankable = x.std(axis=0) > 0
    z = (x[:, rankable] - x[:, rankable].mean(axis=0)) / x[:, rankable].std(axis=0)
    u, singular, _ = np.linalg.svd(np.column_stack([np.ones(len(z)), z]), full_matrices=False)
    rank = singular > singular.max() * max(z.shape) * np.finfo(float).eps
    return u[:, rank]


def residual(x, design):
    matrix = x.to_numpy(dtype=float)
    q = projection(design)
    value = matrix - q @ (q.T @ matrix)
    assert np.allclose(q.T @ value, 0, atol=1e-6)
    return pd.DataFrame(value, index=x.index, columns=x.columns)


def chromosome_moments(x, chrom):
    codes, groups = pd.factorize(chrom, sort=True)
    values = x.to_numpy(dtype=float)
    moments = []
    for index in range(len(groups)):
        block = values[codes == index]
        moments.append(np.r_[len(block), block.sum(axis=0), (block.T @ block).ravel()])
    return np.array(moments)


def covariance(moments, dimension):
    count = moments[:, 0, None, None]
    sums = moments[:, 1 : dimension + 1]
    products = moments[:, dimension + 1 :].reshape(-1, dimension, dimension)
    return products - (sums[:, :, None] * sums[:, None, :]) / count


def correlation(moments, dimension):
    cov = covariance(moments, dimension)
    variance = np.diagonal(cov, axis1=1, axis2=2)
    return cov / np.sqrt(variance[:, :, None] * variance[:, None, :])


def interval(x):
    return tuple(np.quantile(x[np.isfinite(x)], [.025, .975]))


def compare(frame, value_by_age, label, feature, adjustment):
    # Resample whole autosomes using the identical resamples across outcomes and ages.
    n_chrom = frame.chrom.nunique()
    sampled = RNG.integers(0, n_chrom, size=(NULL, n_chrom))
    records = []
    all_r = {}
    for age, value in value_by_age.items():
        moments = chromosome_moments(value, frame.chrom)
        assert len(moments) == n_chrom
        observed = correlation(moments.sum(axis=0)[None, :], value.shape[1])[0]
        np.testing.assert_allclose(observed, np.corrcoef(value.to_numpy(), rowvar=False), atol=1e-8)
        draws = correlation(moments[sampled].sum(axis=1), value.shape[1])
        for metric in OUTCOMES:
            if adjustment == "plus_Bap1_RNA" and metric == "exons":
                continue
            row = value.columns.get_loc(metric)
            for panel in PANELS:
                col = value.columns.get_loc(panel)
                effect = observed[row, col]
                draw = draws[:, row, col]
                low, high = interval(draw)
                all_r[age, metric, panel] = (effect, draw)
                records.append(dict(population=label, feature=feature, adjustment=adjustment, age=age,
                    outcome=metric, external=panel, n=len(frame), pearson=effect, lo=low, hi=high))
            for a, b in itertools.combinations(PANELS, 2):
                first, d1 = all_r[age, metric, a]
                second, d2 = all_r[age, metric, b]
                low, high = interval(d1 - d2)
                name = a + "_minus_" + b
                all_r[age, metric, name] = (first - second, d1 - d2)
                records.append(dict(population=label, feature=feature, adjustment=adjustment, age=age,
                    outcome=metric, external=name, n=len(frame), pearson=first - second, lo=low, hi=high))
    for metric in OUTCOMES:
        if adjustment == "plus_Bap1_RNA" and metric == "exons":
            continue
        for panel in [*PANELS, *(a + "_minus_" + b for a, b in itertools.combinations(PANELS, 2))]:
            e1, d1 = all_r["adult", metric, panel]
            e0, d0 = all_r["early", metric, panel]
            low, high = interval(d1 - d0)
            records.append(dict(population=label, feature=feature, adjustment=adjustment, age="adult_minus_early",
                outcome=metric, external=panel, n=len(frame), pearson=e1 - e0, lo=low, hi=high))
    return records


def normalized_weights(values):
    centered = values - values.mean(axis=0)
    assert (centered.abs().sum(axis=0) > 0).all()
    weights = centered / centered.abs().sum(axis=0)
    np.testing.assert_allclose(weights.sum(axis=0), 0, atol=1e-8)
    np.testing.assert_allclose(weights.abs().sum(axis=0), 1, atol=1e-8)
    return weights


def library_scores(parent, frame, effects, assays, label, feature):
    index = parent.set_index("gid").index.get_indexer(frame.gid)
    assert (index >= 0).all()
    weights = normalized_weights(effects)
    for a, b in itertools.combinations(PANELS, 2):
        weights[a + "_minus_" + b] = weights[a] - weights[b]
    rows = []
    libraries = []
    estimates = {}
    for age in ("early", "adult"):
        for metric in OUTCOMES:
            assay = assays[age + "_" + metric]
            assert assay.valid[index].all()
            for name, weight in weights.items():
                score = assay.matrix[index].T @ weight.to_numpy()
                stats = assay.estimate(score)
                estimates[age, metric, name] = stats
                assert np.isclose(weight.to_numpy() @ assay.change[index], stats["estimate"], atol=1e-8)
                key = dict(population=label, feature=feature, age=age, outcome=metric, external=name, n=len(frame),
                           units=assay.units, stage=assay.stage)
                rows.append(dict(**key, **stats))
                for sample, genotype, value in zip(assay.labels, assay.genotype, score):
                    libraries.append(dict(**key, sample=sample, genotype=genotype, score=value))
    for metric in OUTCOMES:
        for name in weights.columns:
            younger = estimates["early", metric, name]
            adult = estimates["adult", metric, name]
            # Independent Bap1 age cohorts, using the same external gene weights.
            stats = interact(younger, adult)
            units = assays["adult_" + metric].units
            assert units == assays["early_" + metric].units
            rows.append(dict(population=label, feature=feature, age="adult_minus_early", outcome=metric,
                external=name, n=len(frame), units=units, stage="age_interaction", **stats))
    return rows, libraries


def analyses(parent, frame, assays, features):
    rows = []
    score_rows = []
    library_rows = []
    weight_tables = []
    for label, data in (("all", frame), ("outside_selected", frame.loc[~frame.selected].reset_index(drop=True))):
        for feature in features:
            effects = external_effects(data, feature)
            design = data[list(EXTERNAL_CONTEXT)]
            weights = residual(effects, design)
            weights = weights.assign(gid=data.gid, population=label, feature=feature)
            weight_tables.append(weights)
            summary, libraries = library_scores(parent, data, residual(effects, design), assays, label, feature)
            score_rows.extend(summary)
            library_rows.extend(libraries)
            for adjustment in ("unadjusted", "independent_context", "plus_Bap1_RNA"):
                value_by_age = {}
                for age in ("early", "adult"):
                    outcome = data[[age + "_" + name + "_diff" for name in OUTCOMES]].copy()
                    outcome.columns = OUTCOMES
                    value = pd.concat([effects, outcome], axis=1)
                    if adjustment == "independent_context":
                        value = residual(value, design)
                    elif adjustment == "plus_Bap1_RNA":
                        rna = "adult_RNA" if age == "adult" else "p12_RNA"
                        value = residual(value, pd.concat([design, data[[rna]]], axis=1))
                    value_by_age[age] = value
                rows.extend(compare(data, value_by_age, label, feature, adjustment))
    return (pd.DataFrame(rows), pd.DataFrame(score_rows), pd.DataFrame(library_rows),
            pd.concat(weight_tables, ignore_index=True))


def split_responses(parent, frame, assays, features):
    """Estimate control baselines and genotype responses using disjoint Bap1 libraries."""
    index = parent.set_index("gid").index.get_indexer(frame.gid)
    names = sorted(set(SPLIT_BASE) | set(OUTCOMES))
    labels = {metric: train_columns(assays["adult_" + metric]) for metric in names}
    partitions = {metric: "hic" if metric in ("enh", "gene", "enh_gene", "PC1") else
                  "cg" if metric in ("mc", "hmc", "total", "share") else metric for metric in names}
    definitions = {}
    for metric in names:
        a = assays["adult_" + metric]
        group = partitions[metric]
        size = int((a.genotype == 0).sum())
        if group in definitions:
            assert definitions[group] == size
        definitions[group] = size
    rows = []
    assignments = []
    for iteration in range(ROTATIONS):
        split = {group: RNG.choice(np.arange(1, size + 1), size=max(1, size // 2), replace=False)
                 for group, size in definitions.items()}
        baseline = {}
        response = {}
        for metric in names:
            a = assays["adult_" + metric]
            in_train = np.isin(labels[metric], split[partitions[metric]])
            ctrl = a.genotype == 0
            base_mask = in_train & ctrl
            effect_ctrl = ~in_train & ctrl
            case_mask = ~in_train & ~ctrl
            assert base_mask.any() and effect_ctrl.sum() == case_mask.sum() >= 2
            assert a.valid[index].all()
            baseline[metric] = a.matrix[index][:, base_mask].mean(axis=1)
            # Parent's paired-index strata balance the retained groups by design. No biological pairing is assumed.
            response[metric] = a.matrix[index][:, case_mask].mean(axis=1) - a.matrix[index][:, effect_ctrl].mean(axis=1)
            for sample, gen, train in zip(a.labels, a.genotype, in_train):
                role = ("baseline" if gen == 0 else "omit") if train else ("case" if gen else "control")
                assignments.append(dict(rotation=iteration, outcome=metric, sample=sample, genotype=gen, role=role))
        baseline = pd.DataFrame(baseline, index=frame.index)[list(SPLIT_BASE)].add_prefix("control_")
        response = pd.DataFrame(response, index=frame.index)[list(OUTCOMES)]
        for label, mask in (("all", np.ones(len(frame), dtype=bool)), ("outside_selected", ~frame.selected)):
            data = frame.loc[mask]
            for feature in features:
                value = pd.concat([external_effects(data, feature), response.loc[mask]], axis=1)
                design = data[list(EXTERNAL_CONTEXT)]
                adjusted = pd.concat([design, baseline.loc[mask]], axis=1)
                with_RNA = pd.concat([adjusted, response.loc[mask, ["exons"]].rename(columns={"exons": "response_RNA"})], axis=1)
                for adjustment, x in (("independent_context", design), ("with_independent_control_baseline", adjusted),
                                      ("plus_heldout_RNA", with_RNA)):
                    resid = residual(value, x)
                    for metric in OUTCOMES:
                        if metric == "exons" and adjustment == "plus_heldout_RNA":
                            continue
                        estimates = resid[list(PANELS)].corrwith(resid[metric])
                        for panel in PANELS:
                            rows.append(dict(rotation=iteration, population=label, feature=feature,
                                adjustment=adjustment, outcome=metric, external=panel, n=len(data), pearson=estimates[panel]))
                        for a, b in itertools.combinations(PANELS, 2):
                            rows.append(dict(rotation=iteration, population=label, feature=feature,
                                adjustment=adjustment, outcome=metric, external=a+"_minus_"+b,
                                n=len(data), pearson=estimates[a]-estimates[b]))
    rows = pd.DataFrame(rows)
    summary = rows.groupby(["population", "feature", "adjustment", "outcome", "external", "n"], as_index=False).pearson.agg(
        median="median", smallest="min", largest="max", mean="mean")
    return rows, summary, pd.DataFrame(assignments)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw",action="store_true",help="Replicate with independent raw core gene effects and matching pooled features")
    args=parser.parse_args()
    parent, frame = common_population(args.raw)
    # Obtain the already-established per-library assay matrices using the parent's original implementation.
    original = coords()
    assert original.gid.equals(parent.gid)
    relevant = set(OUTCOMES) | set(SPLIT_BASE)
    assays = {a.age + "_" + a.name: a for a in profiles(original, "lab100") if a.name in relevant}
    for age in ("early", "adult"):
        for metric in OUTCOMES:
            assay = assays[age + "_" + metric]
            assert np.allclose(assay.change, parent[age + "_" + metric + "_diff"], equal_nan=True, atol=1e-7)
    print("Common primary long genes", len(frame), "outside selected", int((~frame.selected).sum()), flush=True)
    suffix="_raw" if args.raw else ""
    features=("exons","FANS_body","pooled_exons","pooled_FANS_body") if args.raw else ("exons","FANS_body")
    frame.to_csv(OUT / ("continuous_chromatin_common"+suffix+".tsv.gz"), sep="\t", index=False)
    for name, result in zip(("correlations", "library_signature_models", "library_signatures", "weights"),
                            analyses(parent, frame, assays, features)):
        extension = ".tsv.gz" if name in ("library_signatures", "weights") else ".tsv"
        result.to_csv(OUT / ("continuous_chromatin_" + name + suffix + extension), sep="\t", index=False)
    for name, result in zip(("split_rotations", "split_summary", "split_samples"),
                            split_responses(parent, frame, assays,features)):
        extension = ".tsv" if name == "split_summary" else ".tsv.gz"
        result.to_csv(OUT / ("continuous_chromatin_" + name + suffix + extension), sep="\t", index=False)
    print("Finished continuous joint RNA/chromatin analysis", flush=True)


if __name__ == "__main__":
    main()
