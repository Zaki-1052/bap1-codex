#!/usr/bin/env python
# research/investigations/perturbation_rna/sample_scores.py
"""Use Bap1 biological libraries to estimate published signature differences.

The fixed panels and equal gene weights define RNA signatures. Adult library
strata carry matched reported age, sex, collection, and birth dates. Early
models adjust for sex and age.
"""
from pathlib import Path
import argparse
import itertools
import numpy as np
import pandas as pd
import scipy.stats as stats
import statsmodels.formula.api as smf

HERE = Path(__file__).resolve().parent
RESULT = HERE / "results"
RNA = HERE.parent / "rna/tables"
AUTOSOMES = [f"chr{i}" for i in range(1, 20)]


def library_inputs(stage):
    meta = pd.read_table(RNA / "public_rnaseq_biology.tsv")
    meta = meta.loc[meta.stage.eq(stage)]
    if stage == "adult":
        original = pd.read_table(RNA / "adult_te_genes.tsv")
        counts = original.set_index("gene_id_unversioned")
        cols = [name for name in counts.columns if name.startswith("normalized_")]
        counts = counts[cols].rename(columns=lambda name: name.removeprefix("normalized_"))
        meta["sample"] = meta.public_name
        meta["pair"] = meta.public_name.str.extract(r"(\d+)$").astype(int)
        for _, group in meta.groupby("pair"):
            assert len(group) == 2 and group.condition.nunique() == 2
            for column in ("age_days", "sex", "collection_date", "birth_date"):
                assert group[column].nunique() == 1
    else:
        counts = pd.read_table(RNA / "salmon_p12_adjusted_normalized_counts.tsv")
        counts["gid"] = counts.gene_id.str.split(".").str[0]
        counts = counts.set_index("gid").drop(columns="gene_id")
        meta["sample"] = meta.accession
    assert set(meta["sample"]) == set(counts.columns)
    assert counts.index.is_unique
    # TE release retains annotation rows not quantified in any library.
    counts = counts.dropna(how="all")
    assert counts.notna().all().all()
    return counts, meta


def evaluate(values, meta):
    df = meta.merge(values.rename("value").rename_axis("sample").reset_index(),
                    on="sample", validate="one_to_one")
    df["mutant"] = df.condition.eq("mut").astype(int)
    stage = df.stage.iloc[0]
    formula = "value ~ mutant + C(pair)" if stage == "adult" else "value ~ mutant + C(sex) + C(age_days)"
    model = smf.ols(formula, data=df).fit()
    low, high = model.conf_int().loc["mutant"]
    return dict(mut_minus_ctrl=model.params["mutant"], ci_low=low, ci_high=high,
                pvalue=model.pvalues["mutant"], residual_df=model.df_resid,
                control_mean=df.loc[df.mutant.eq(0), "value"].mean(),
                mutant_mean=df.loc[df.mutant.eq(1), "value"].mean())


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--suffix",default="")
    args=parser.parse_args()
    suffix="_"+args.suffix if args.suffix else ""
    panels = pd.read_table(RESULT / f"published_gene_sets{suffix}.tsv")
    effects = pd.read_table(RESULT / "bap1_effects.tsv.gz")
    memberships = panels.groupby(["panel", "direction"]).gid.apply(set).to_dict()
    out_rows = []
    library_rows = []
    background_rows = []
    for stage in ("adult", "p12"):
        counts, meta = library_inputs(stage)
        eligible = effects.query("stage == @stage and baseline >= 10")
        eligible = eligible[eligible.chrom.isin(AUTOSOMES) & eligible.bap1.notna()].set_index("gid")
        eligible = eligible.loc[eligible.index.intersection(counts.index)].copy()
        logcounts = np.log2(counts.loc[eligible.index] + 1)
        # Match control expression and gene length. Joint decile classes provide
        # most reference genes for almost every selected gene.
        eligible["length_class"] = pd.qcut(np.log10(eligible.length), 10, labels=False)
        eligible["expression_class"] = pd.qcut(np.log2(eligible.baseline), 10, labels=False)
        sets = dict(memberships)
        for a, b in itertools.combinations(["etv1", "top1_2b", "brd4"], 2):
            A = memberships[(a, "loss")]
            B = memberships[(b, "loss")]
            sets[(f"{a}_only_vs_{b}", "loss")] = A - B
            sets[(f"{b}_only_vs_{a}", "loss")] = B - A
            sets[(f"{a}_and_{b}", "loss")] = A & B
        measurements = {}
        for (panel, direction), genes in sets.items():
            # Treat each original membership as a separate, fixed signature.
            selected = eligible.loc[eligible.index.isin(genes)]
            other = eligible.loc[~eligible.index.isin(genes)]
            if len(selected) < 3:
                continue
            raw_score = logcounts.loc[selected.index].mean(axis=0)
            matched_scores = []
            used = selected.iloc[0:0]
            for (length, expression), members in selected.groupby(["length_class", "expression_class"]):
                group = other[(other.length_class == length) & (other.expression_class == expression)]
                if group.empty:
                    continue
                used = pd.concat([used, members])
                weight = len(members)
                matched_scores.append((weight, logcounts.loc[group.index].mean(axis=0)))
                background_rows.append(dict(stage=stage, panel=panel, direction=direction,
                                            length_class=length, expression_class=expression,
                                            n_selected=len(members), n_background=len(group)))
            if used.empty:
                raise RuntimeError(f"No matched background {panel}, {stage}")
            matched_background = (sum(weight * score for weight, score in matched_scores) /
                                  sum(weight for weight, score in matched_scores))
            match_score = logcounts.loc[used.index].mean(axis=0) - matched_background
            for measure, score, n in [("raw", raw_score, len(selected)),
                                      ("matched_background", match_score, len(used))]:
                measurements[(panel, direction, measure)] = score
                row = evaluate(score, meta)
                out_rows.append(dict(stage=stage, panel=panel, direction=direction,
                                     measure=measure, n_genes=n, **row))
                for library, val in score.items():
                    library_rows.append(dict(stage=stage, panel=panel, direction=direction,
                                             measure=measure, sample=library, score=val))
        for measure in ("raw", "matched_background"):
            scores = {}
            for panel in ("etv1", "brd4", "top1_2b"):
                scores[panel] = measurements[(panel, "gain", measure)] - measurements[(panel, "loss", measure)]
                out_rows.append(dict(stage=stage, panel=panel, direction="gain_minus_loss",
                                     measure=measure, n_genes=np.nan, **evaluate(scores[panel], meta)))
            for a, b in itertools.combinations(["etv1", "brd4", "top1_2b"], 2):
                out_rows.append(dict(stage=stage, panel=f"{a}_minus_{b}", direction="signature_difference",
                                     measure=measure, n_genes=np.nan,
                                     **evaluate(scores[a] - scores[b], meta)))
                out_rows.append(dict(stage=stage, panel=f"{a}_minus_{b}", direction="loss_difference",
                                     measure=measure, n_genes=np.nan,
                                     **evaluate(measurements[(a, "loss", measure)] -
                                                measurements[(b, "loss", measure)], meta)))
    pd.DataFrame(out_rows).to_csv(RESULT / f"signature_library_models{suffix}.tsv", sep="\t", index=False)
    pd.DataFrame(library_rows).to_csv(RESULT / f"signature_library_scores{suffix}.tsv", sep="\t", index=False)
    pd.DataFrame(background_rows).to_csv(RESULT / f"signature_library_background{suffix}.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
