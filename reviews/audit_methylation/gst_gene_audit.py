# research/reviews/audit_methylation/gst_gene_audit.py
"""Audit old GST gene summaries, significance/weighting and the ratio analysis."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from scipy import stats
from scipy.stats.contingency import odds_ratio
from gst_legacy_overlap import ROOT, DOWNSTREAM, PEAKS, TABLES, read_dmr, AUTOSOMES

MARKS = ["gb_log2fc", "k119ub_fold", "mc_diff", "hmc_diff", "k27ac_fold", "k27me3_fold"]


def peak_aggregate(peaks):
    annotated = peaks[peaks.SYMBOL.notna() & (peaks.SYMBOL != "")].copy()
    annotated["up"] = (annotated.FDR < .05) & (annotated.Fold > 0)
    annotated["down"] = (annotated.FDR < .05) & (annotated.Fold < 0)
    annotated["abs_distance"] = annotated.distanceToTSS.abs()
    annotated["old_weight"] = annotated.Conc.where(annotated.Conc > 0, 0)
    annotated["old_numerator"] = annotated.Fold * annotated.old_weight
    annotated["linear_weight"] = 2**annotated.Conc
    annotated["linear_numerator"] = annotated.Fold * annotated.linear_weight
    # Sum linearized concentrations over the annotated peaks as a descriptive
    # ratio. This is not whole-gene signal nor a library-level statistical test.
    annotated["linear_ctrl"] = 2**annotated.Conc_ctrl
    annotated["linear_mut"] = 2**annotated.Conc_mut
    genes = annotated.groupby("SYMBOL").agg(
        num_up=("up", "sum"), num_down=("down", "sum"),
        num_peaks=("Fold", "size"), mean_fold=("Fold", "mean"),
        old_weight=("old_weight", "sum"), old_numerator=("old_numerator", "sum"),
        linear_weight=("linear_weight", "sum"), linear_numerator=("linear_numerator", "sum"),
        linear_ctrl=("linear_ctrl", "sum"), linear_mut=("linear_mut", "sum")
    )
    nearest = annotated.sort_values("abs_distance", kind="stable").drop_duplicates("SYMBOL").set_index("SYMBOL")
    genes = genes.join(nearest[["Fold", "FDR", "annotation", "distanceToTSS"]].rename(columns={
        "Fold": "nearest_fold", "FDR": "nearest_fdr", "annotation": "nearest_annotation"}))
    genes["weighted_log_fold"] = genes.old_numerator / genes.old_weight
    genes["weighted_linear_fold"] = genes.linear_numerator / genes.linear_weight
    genes["peak_aggregate_log_ratio"] = np.log2(genes.linear_mut / genes.linear_ctrl)
    genes["classes_any"] = np.select(
        [(genes.num_up > 0) & (genes.num_down > 0), genes.num_up > 0, genes.num_down > 0],
        ["both", "up_only", "down_only"], default="below_threshold"
    )
    genes["classes_nearest"] = np.select(
        [(genes.nearest_fdr < .05) & (genes.nearest_fold > 0),
         (genes.nearest_fdr < .05) & (genes.nearest_fold < 0)],
        ["up_only", "down_only"], default="below_threshold"
    )
    return genes, annotated


def summaries(master, classes, label):
    rows = []
    for name, sub in master.groupby(classes, dropna=False):
        for mark in MARKS:
            values = sub[mark].dropna()
            if mark == "gb_log2fc":  # reproduce section 60 signal-class restriction
                values = sub.loc[sub.gb_signal_class == "quantifiable", mark].dropna()
            if len(values) == 0:
                continue
            rows.append({"definition": label, "GST_class": name, "mark": mark,
                         "n_group": len(sub), "n_mark": len(values),
                         "mean": values.mean(), "median": values.median(),
                         "positive_n": (values > 0).sum(), "negative_n": (values < 0).sum()})
    return pd.DataFrame(rows)


def define_profiles(master, genes, output):
    m = master.merge(genes, left_on="gene", right_index=True, how="left", validate="one_to_one")
    m["legacy_classes"] = np.select(
        [(m.mecp2_nearest_fdr < .05) & (m.mecp2_mean_fold > 0),
         (m.mecp2_nearest_fdr < .05) & (m.mecp2_mean_fold < 0)],
        ["up_only", "down_only"], default="below_threshold_or_missing"
    )
    m["profile_classes_missing_separate"] = m.legacy_classes.where(m.mecp2_nearest_fdr.notna(), "legacy_missing")
    m["classes_any"] = m.classes_any.fillna("no_annotated_peak")
    m["classes_nearest"] = m.classes_nearest.fillna("no_annotated_peak")
    m["nearest_from_legacy_population"] = m.classes_nearest.where(m.mecp2_nearest_fdr.notna(), "legacy_missing")
    disagreement = m[(m.mecp2_nearest_fdr < .05) & (m.mecp2_mean_fold*m.nearest_fold < 0)]
    assert len(disagreement) == 4
    mismatch = disagreement[["gene", "nearest_fold", "nearest_fdr", "mecp2_mean_fold",
                             "weighted_log_fold", "weighted_linear_fold", "peak_aggregate_log_ratio",
                             "num_up", "num_down", "classes_any", "legacy_classes"]]
    mismatch.to_csv(output / "GST_sign_mismatches.tsv", index=False, sep="\t")
    pd.crosstab([m.legacy_classes, m.mecp2_nearest_fdr.notna()], [m.classes_any, m.classes_nearest]).to_csv(
        output / "GST_class_crosswalk.tsv", sep="\t")
    available = m.mecp2_mean_fold.notna() & m.weighted_log_fold.notna()
    error = abs(m.loc[available, "mecp2_mean_fold"] - m.loc[available, "weighted_log_fold"]).max()
    assert error < 1e-10, error
    weights = m.loc[available, ["mecp2_mean_fold", "weighted_linear_fold", "peak_aggregate_log_ratio", "mean_fold"]]
    reports = []
    for target in weights.columns[1:]:
        reports.append({"comparison": target, "n": len(weights), "spearman": weights.corr(method="spearman").loc[target, "mecp2_mean_fold"],
                        "sign_disagreement": (weights[target]*weights.mecp2_mean_fold < 0).sum()})
    pd.DataFrame(reports).to_csv(output / "GST_weighting_sensitivity.tsv", sep="\t", index=False)
    profiles = pd.concat([summaries(m, col, col) for col in [
        "legacy_classes", "profile_classes_missing_separate", "nearest_from_legacy_population", "classes_nearest", "classes_any"]])
    profiles.to_csv(output / "GST_profile_revisions.tsv", sep="\t", index=False)
    # Keep group labels with original and replacement summary quantities.
    m.to_csv(output / "GST_gene_classes.tsv.gz", sep="\t", index=False)
    return m, profiles


def make_odds(a, b):
    table = np.array([[(a > 0).sum(), (a <= 0).sum()], [(b > 0).sum(), (b <= 0).sum()]])
    result = odds_ratio(table)
    ci = result.confidence_interval()
    return {"n_1": len(a), "positive_1": (a > 0).sum(), "median_1": a.median(),
            "n_2": len(b), "positive_2": (b > 0).sum(), "median_2": b.median(),
            "OR": result.statistic, "CI_low": ci.low, "CI_high": ci.high,
            "fisher_p": stats.fisher_exact(table).pvalue}


def no_meth_candidates(master, genes, dmr, output):
    listed = pd.read_table(TABLES / "65_mecp2_bound_no_methylation_genes.tsv")
    assert not listed.gene.duplicated().any()
    master["in_legacy_list"] = master.gene.isin(listed.gene)
    # Independent reproduction using archived DMR q and any assigned gain peak.
    mc = dmr.sort_values("dmr_qvalue", kind="stable").drop_duplicates("gene").set_index("gene")
    mc = mc.join(genes, how="inner", validate="one_to_one")
    candidate = mc[(mc.dmr_qvalue >= .05) & (mc.num_up > 0)]
    # A discrepancy would require tracing version differences, not automatic
    # acceptance of the exact legacy list definition.
    shown = set(listed.gene)
    rebuilt = set(candidate.index)
    print("Section 67 list", len(shown), "rebuilt", len(rebuilt), "intersection", len(shown & rebuilt),
          "list only", sorted(shown - rebuilt)[:20], "reconstruction only", sorted(rebuilt-shown)[:20])
    counts = []
    for label, population, case in [
        ("legacy_list_vs_all_K119ub", master, master.in_legacy_list),
        ("legacy_list_vs_DMR_and_GST_tested", master[master.mc_q.notna() & (master.num_peaks > 0)], master.in_legacy_list),
        ("legacy_list_vs_GST_tested_mC_below_q", master[(master.mc_q >= .05) & (master.num_peaks > 0)], master.in_legacy_list),
        ("legacy_list_if_both_CG_below_q_vs_GST_tested_same", master[(master.mc_q >= .05) & (master.hmc_q >= .05) & (master.num_peaks > 0)], master.in_legacy_list),
        ("all_original_GST_tested_mC_below_q_any_gain", master[(master.mc_q >= .05) & (master.num_peaks > 0)], master.num_up > 0),
        ]:
        valid = population[np.isfinite(population.gb_log2fc)]
        c = case.reindex(valid.index)
        if c.isna().any():
            raise ValueError("Classification alignment failed")
        row = {"definition": label, **make_odds(valid.loc[c, "gb_log2fc"], valid.loc[~c, "gb_log2fc"])}
        counts.append(row)
    pd.DataFrame(counts).to_csv(output / "GST_no_mC_K119ub_OR.tsv", sep="\t", index=False)
    # Preserve exact list and compare both CG changes with the original threshold.
    methyl = pd.read_table(TABLES / "diffbind_gene_level_all_marks.tsv")
    z = listed.merge(methyl[["gene","mc_ctrl","mc_diff","mc_q","hmc_ctrl","hmc_diff","hmc_q"]],
                     on="gene", validate="one_to_one", suffixes=("_listed",""))
    z = z.merge(genes[["num_up", "num_down", "num_peaks", "nearest_fold","nearest_fdr"]], left_on="gene", right_index=True, validate="one_to_one")
    assert len(z) == len(listed)
    print("List hmc q<.05:", (z.hmc_q < .05).sum(), "nearest calls with gain:",
          ((z.nearest_fdr<.05)&(z.nearest_fold>0)).sum(), "losses:", ((z.nearest_fdr<.05)&(z.nearest_fold<0)).sum())
    print("Control 5mCG median:", z.mc_ctrl.median(), "range:", z.mc_ctrl.min(), z.mc_ctrl.max())
    print("MC abs >1 pp", (z.mc_diff.abs() > .01).sum(), "HMC abs >1 pp", (z.hmc_diff.abs() > .01).sum())
    z.to_csv(output / "GST_no_mC_legacy_candidates.tsv.gz", sep="\t", index=False)

    # Existing count-based reanalysis; include both components and equivalence in
    # total modC, without treating absence of a nominal call as equivalence.
    eq = pd.read_table(ROOT / "research/investigations/counts/results/genes_sex_batch_equivalence.tsv.gz")
    models = pd.read_table(ROOT / "research/investigations/counts/results/genes_sex_batch_models.tsv.gz")
    edge = models[models.method == "edgeR"].pivot(index="source_idx", columns="mark", values="q").add_prefix("edge_q_")
    paired = eq.join(edge, on="source_idx", validate="many_to_one")
    selected_keys = mc.loc[mc.index.intersection(shown)].rename_axis("gene").reset_index()[["gene","chr","start","end"]]
    selected_keys = selected_keys.rename(columns={"gene":"name","chr":"chrom"})
    linked = selected_keys.merge(paired, how="left", on=["name","chrom","start","end"], validate="one_to_one")
    linked.to_csv(output / "GST_no_mC_count_reanalysis.tsv", sep="\t", index=False)
    print("Candidate exact records with analysis", linked.analysis.sum(skipna=True), "table n", len(linked))
    for col in [c for c in linked if c.startswith("edge_q") or c.startswith("total_inside_q")]:
        print(col, "tested", linked[col].notna().sum(), "<.05",(linked[col]<.05).sum())
    return z


def r2(y, x):
    cov = np.column_stack([np.ones(len(y)), x])
    beta = np.linalg.lstsq(cov, y, rcond=None)[0]
    res = y-cov @ beta
    return 1-res.var()/y.var()


def ratio_analysis(genes, output):
    data = pd.read_table(TABLES / "diffbind_gene_level_all_marks.tsv")
    k119 = pd.read_table(DOWNSTREAM / "data/k119ub_gene_signal.tsv").rename(columns={"symbol":"gene"})
    d = data.merge(genes[["mean_fold"]], left_on="gene", right_index=True, how="inner", validate="one_to_one")
    d = d.merge(k119[["gene","gb_log2fc"]], on="gene", how="inner", validate="one_to_one")
    d = d.dropna(subset=["mean_fold","gb_log2fc","mc_diff","hmc_diff"])
    d["quadrant"] = np.select(
        [(d.mc_diff>0)&(d.hmc_diff<0), (d.mc_diff<0)&(d.hmc_diff>0),
         (d.mc_diff>0)&(d.hmc_diff>0), (d.mc_diff<0)&(d.hmc_diff<0)],
        ["mC_up_hmC_down","mC_down_hmC_up","both_up","both_down"], default="zero"
    )
    ratio_ok = (d.hmc_diff.abs() > .001) & ((d.mc_diff * d.hmc_diff) < 0)
    d["log_ratio"] = np.nan
    d.loc[ratio_ok, "log_ratio"] = np.log2(d.loc[ratio_ok,"mc_diff"] / -d.loc[ratio_ok,"hmc_diff"])
    selected = d[d.log_ratio.notna()]
    assert len(selected) == 12149, len(selected)
    cat = []
    for name, sub in [("all_finite", d), ("legacy_ratio_finite", selected)]:
        for q, rows in sub.groupby("quadrant"):
            cat.append({"population":name,"quadrant":q,"n":len(rows),
                        "median_GST_fold":rows.mean_fold.median(),
                        "median_K119ub":rows.gb_log2fc.median()})
    pd.DataFrame(cat).to_csv(output / "ratio_population.tsv", sep="\t", index=False)
    model_rows = []
    for label, df in [
        ("legacy_ratio_finite", selected),
        ("canonical_only", selected[selected.quadrant=="mC_up_hmC_down"]),
        ("reverse_only", selected[selected.quadrant=="mC_down_hmC_up"]),
    ]:
        y = df.mean_fold.to_numpy()
        k = df.gb_log2fc.to_numpy()
        ratio = df.log_ratio.to_numpy()
        mc = df.mc_diff.to_numpy()
        hmc = df.hmc_diff.to_numpy()
        row = {"population":label,"n":len(df),
               "rho_ratio":stats.spearmanr(y,ratio).statistic,
               "rho_K119ub":stats.spearmanr(y,k).statistic,
               "R2_ratio":r2(y,ratio),"R2_K119ub":r2(y,k),
               "R2_K119ub_plus_ratio":r2(y,np.column_stack([k,ratio])),
               "R2_K119ub_times_ratio":r2(y,np.column_stack([k,ratio,k*ratio])),
               "R2_CG_component_deltas":r2(y,np.column_stack([mc,hmc])),
               "R2_K119ub_plus_CG_component_deltas":r2(y,np.column_stack([k,mc,hmc]))}
        model_rows.append(row)
    y = d.mean_fold.to_numpy()
    k = d.gb_log2fc.to_numpy()
    mc = d.mc_diff.to_numpy()
    hmc = d.hmc_diff.to_numpy()
    model_rows.append({"population":"all_finite","n":len(d),
                       "rho_K119ub":stats.spearmanr(y,k).statistic,"R2_K119ub":r2(y,k),
                       "R2_CG_component_deltas":r2(y,np.column_stack([mc,hmc])),
                       "R2_K119ub_plus_CG_component_deltas":r2(y,np.column_stack([k,mc,hmc]))})
    pd.DataFrame(model_rows).to_csv(output / "ratio_model_revisions.tsv", sep="\t", index=False)


def dedup_pair_check(output):
    key = ["chr","start","end","gene"]
    mc, hmc = [read_dmr(k) for k in ["mc", "hmc"]]
    mc_d, hmc_d = [d.sort_values("dmr_qvalue", kind="stable").drop_duplicates("gene") for d in [mc,hmc]]
    key_join = mc_d[key].merge(hmc_d[key], on="gene", suffixes=("_mc","_hmc"), validate="one_to_one")
    mismatch = key_join[~((key_join.chr_mc==key_join.chr_hmc)&(key_join.start_mc==key_join.start_hmc)&(key_join.end_mc==key_join.end_hmc))]
    print("Separate q dedup mC", len(mc_d), "hmC",len(hmc_d),"shared_symbols",len(key_join),"mismatch",len(mismatch))
    mismatch.to_csv(output / "independent_q_dedup_wrong_intervals.tsv", sep="\t", index=False)
    return mc


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    print("read peaks")
    peaks = pd.read_table(PEAKS / "MeCP2_annotated.txt")
    genes, annotated = peak_aggregate(peaks)
    print("Peak table n", len(peaks), "annotated symbols", len(genes),
          "sig up/down in annotated subset", (annotated.up).sum(), (annotated.down).sum(),
          "nonpositive log concentration", (peaks.Conc <= 0).sum())
    print("gene assignment")
    master = pd.read_table(TABLES / "59_quadrant_master.tsv")
    m, profiles = define_profiles(master, genes, args.output)
    print("classes",m.legacy_classes.value_counts().to_dict(), m.classes_any.value_counts().to_dict())
    print("legacy missing", m.mecp2_nearest_fdr.isna().sum(),
          "with independently known peak", (m.mecp2_nearest_fdr.isna() & (m.num_peaks > 0)).sum())
    print("profile differences:")
    print(profiles[(profiles.mark=="gb_log2fc")].to_string(index=False))
    dmr = dedup_pair_check(args.output)
    no_meth_candidates(m, genes, dmr, args.output)
    print("ratio audit")
    ratio_analysis(genes, args.output)


if __name__ == "__main__":
    main()
