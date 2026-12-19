#!/usr/bin/env python
# research/investigations/perturbation_rna/selected.py
"""Compare published transcript sets to Bap1 genome-wide gene estimates."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr
import statsmodels.api as sm

HERE = Path(__file__).resolve().parent
RESULT = HERE / "results"
LAB = HERE.parent / "rna/tables"
ZHAO = HERE.parent / "nuclear/results"
RNG = np.random.default_rng(4573)
AUTOSOMES = [f"chr{i}" for i in range(1, 20)]
CANDIDATES = ["Etv1", "Bap1", "Brd4", "Top1", "Top2b", "Zic1", "Zic2", "Eomes",
              "Tet1", "Tet2", "Tet3", "Dnmt1", "Dnmt3a", "Dnmt3b", "Slc2a3",
              "Slc23a2", "Slc23a1", "Slc8a1", "Rims1", "Ubash3b", "Pld5",
              "Grin2c", "Gabra6", "Neurod1", "Barhl1", "Cbln1", "Cbln3",
              "Cntnap5a", "Nkain3", "Bdnf", "Hdac11", "Ldlrad3", "Gpr176",
              "Mki67", "Gli2", "Top2a", "Cdk1"]


def unversion(series):
    return series.str.split(".").str[0]


def source_ids():
    tx = pd.read_table(LAB / "gencode_vM10_transcript_gene.tsv")
    tx["tx"] = unversion(tx.transcript_id)
    tx["gid"] = unversion(tx.gene_id)
    assert tx.tx.is_unique
    return tx[["tx", "gid", "gene_symbol"]]


def map_transcripts():
    tx = source_ids()
    sig = pd.read_table(ZHAO / "perturbed_transcripts.tsv.gz")
    sig["panel"] = sig.perturbation
    sig["panel_type"] = "supplement_table3"
    sig["effect"] = sig.logFC
    assert (sig.FDR < 0.01).all()
    long = pd.read_table(ZHAO / "long_transcripts.tsv.gz")
    long["panel"] = long.group
    long["panel_type"] = "contact_long_gene"
    long["effect"] = long.logFC
    long["direction"] = np.where(long.group.str.endswith("loss"), "loss", "gain")
    assert (long.loc[long.effect.notna(), "effect"].abs() > 0.585).all()
    cols = ["tx", "name", "panel_type", "panel", "direction", "effect", "source_row"]
    both = pd.concat([sig[cols], long[cols]], ignore_index=True)
    both = both.merge(tx, on="tx", how="left", validate="many_to_one")
    # Stable transcript mapping has priority. Name mismatch is explicitly retained.
    both["same_symbol"] = both["name"].eq(both.gene_symbol)
    both.to_csv(RESULT / "published_transcript_mapping.tsv.gz", sep="\t", index=False)
    print(both.groupby(["panel_type", "panel"]).agg(
        rows=("tx", "size"), mapped=("gid", "count"), genes=("gid", "nunique"),
        same_symbol=("same_symbol", "sum"), numeric_effect=("effect", "count")))
    selected = []
    for (kind, panel, gid), group in both.dropna(subset=["gid"]).groupby(["panel_type", "panel", "gid"]):
        directions = group.direction.unique()
        label = directions[0] if len(directions) == 1 else "conflict"
        selected.append(dict(panel_type=kind, panel=panel, gid=gid, direction=label,
                             n_transcripts=len(group), numeric_effect=group.effect.notna().sum(),
                             published_effect=group.effect.median(),
                             all_symbols=";".join(sorted(set(group.name.dropna())))))
    return pd.DataFrame(selected)


def bap1_inputs():
    adult = pd.read_table(LAB / "adult_te_age_sex_adjusted_genes.tsv")
    adult_unadj = pd.read_table(LAB / "adult_te_genes.tsv")
    adc = adult_unadj.loc[:, adult_unadj.columns.str.startswith("normalized_RNAseqLateCtrl")].mean(axis=1)
    adc.index = adult_unadj.gene_id_unversioned
    adult["baseline"] = adult.gene_id_unversioned.map(adc)
    early = pd.read_table(LAB / "salmon_p12_adjusted_genes.tsv")
    early_names = pd.read_table(LAB / "public_rnaseq_biology.tsv")
    early_ctrl = early_names.loc[early_names.stage.eq("p12") & early_names.condition.eq("ctrl"), "accession"]
    early_counts = pd.read_table(LAB / "salmon_p12_adjusted_normalized_counts.tsv")
    pbc = early_counts[early_ctrl].mean(axis=1)
    pbc.index = unversion(early_counts.gene_id)
    early["baseline"] = early.gene_id_unversioned.map(pbc)
    output = []
    for stage, frame in [("adult", adult), ("p12", early)]:
        assert frame.gene_id_unversioned.is_unique
        frame = frame.rename(columns={"gene_id_unversioned": "gid", "log2FoldChange": "bap1",
                                      "gene_symbol": "symbol", "lfcSE": "se", "padj": "q"})
        frame["length"] = frame.end - frame.start
        assert frame.length.gt(0).all()
        frame["block"] = frame.chrom + ":" + ((frame.start + frame.end)//2//5000000).astype(str)
        frame["stage"] = stage
        output.append(frame[["stage", "gid", "symbol", "chrom", "start", "end", "length",
                             "block", "baseline", "bap1", "se", "q", "biotype"]])
    return pd.concat(output, ignore_index=True)


def correlation_rows(table, stage, panel, threshold):
    rows = []
    x = table.published_effect.to_numpy()
    y = table.bap1.to_numpy()
    valid = np.isfinite(x) & np.isfinite(y)
    for subgroup, keep in [("all", valid), ("loss", valid & (x < 0)), ("gain", valid & (x > 0))]:
        if keep.sum() < 5:
            continue
        rows.append(dict(stage=stage, panel=panel, threshold=threshold,
                         group=subgroup, n=int(keep.sum()),
                         pearson=pearsonr(x[keep], y[keep]).statistic,
                         spearman=spearmanr(x[keep], y[keep]).statistic))
    return rows


def direction_metrics(frame, stage, panel, direction, threshold, long_genes):
    """Compare the Bap1 direction with a fixed original RNA set and the background."""
    target = frame.direction.eq(direction).to_numpy()
    background = frame.direction.isna().to_numpy()
    # Comparison group means not listed in this specific selected panel.
    keep = target | background
    if long_genes:
        keep &= frame.length.ge(100000).to_numpy()
    data = frame.loc[keep].copy()
    selected = data.direction.eq(direction).to_numpy()
    if selected.sum() < 3 or (~selected).sum() < 3:
        return []
    sign = -1 if direction == "loss" else 1
    val = sign * data.bap1.to_numpy()
    length = np.log10(data.length.to_numpy())
    baseline = np.log2(data.baseline.to_numpy() + 1)
    # Flexible additive adjustment for broad length/abundance differences. Use
    # quantile categories derived from the complete eligible background.
    lc = pd.qcut(length, 10, duplicates="drop")
    bc = pd.qcut(baseline, 10, duplicates="drop")
    design = pd.concat([pd.Series(selected.astype(int), name="selected"),
                        pd.get_dummies(lc, dtype=float, drop_first=True, prefix="length"),
                        pd.get_dummies(bc, dtype=float, drop_first=True, prefix="baseline")], axis=1)
    design = sm.add_constant(design)
    fitted = sm.OLS(val, design).fit(cov_type="cluster", cov_kwds={"groups": data.block.to_numpy()})
    low, high = fitted.conf_int().loc["selected"].tolist()
    output = []
    for population, group in [("selected", selected), ("other_not_listed", ~selected)]:
        y = val[group]
        q = data.q.to_numpy()[group]
        n = len(y)
        output.append(dict(stage=stage, panel=panel, direction=direction,
                           threshold=threshold, long_genes=long_genes,
                           population=population, n=n,
                           mean_signed=float(y.mean()), median_signed=float(np.median(y)),
                           n_concordant=int((y > 0).sum()), n_opposite=int((y < 0).sum()),
                           n_nearzero=int((np.abs(y) < .1).sum()),
                           n_concordant_large=int((y >= .25).sum()),
                           n_opposite_large=int((y <= -.25).sum()),
                           n_concordant_fdr05=int(((y > 0) & (q < .05)).sum()),
                           n_opposite_fdr05=int(((y < 0) & (q < .05)).sum()),
                           median_gene_length=float(np.median(data.length.to_numpy()[group])),
                           median_baseline=float(np.median(data.baseline.to_numpy()[group])),
                           conditional_difference=fitted.params["selected"],
                           conditional_ci_low=low, conditional_ci_high=high,
                           clusters=data.block.nunique()))
    return output


def main():
    selected = map_transcripts()
    selected.to_csv(RESULT / "published_gene_sets.tsv", sep="\t", index=False)
    effects = bap1_inputs()
    effects.to_csv(RESULT / "bap1_effects.tsv.gz", sep="\t", index=False)
    joined = selected.merge(effects, on="gid", how="left", validate="many_to_many")
    joined.to_csv(RESULT / "published_gene_bap1_effects.tsv.gz", sep="\t", index=False)
    correlations = []
    rows = []
    for (kind, panel), genes in selected.groupby(["panel_type", "panel"]):
        for stage, gene_effects in effects.groupby("stage"):
            complete = gene_effects.merge(genes, on="gid", how="left", validate="one_to_one")
            eligible = complete.chrom.isin(AUTOSOMES) & complete.bap1.notna()
            for threshold in (10, 50):
                frame = complete.loc[eligible & complete.baseline.ge(threshold)]
                target = frame.loc[frame.direction.isin(["loss", "gain"])]
                correlations.extend(correlation_rows(target, stage, panel, threshold))
                for direction in ("loss", "gain"):
                    for long_genes in (False, True):
                        rows.extend(direction_metrics(frame, stage, panel, direction, threshold, long_genes))
    pd.DataFrame(correlations).to_csv(RESULT / "selected_correlations.tsv", sep="\t", index=False)
    pd.DataFrame(rows).to_csv(RESULT / "selected_direction_metrics.tsv", sep="\t", index=False)
    candidate = effects[effects.symbol.isin(CANDIDATES)].merge(
        selected, on="gid", how="left", validate="many_to_many")
    candidate.to_csv(RESULT / "candidate_selected_effects.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
