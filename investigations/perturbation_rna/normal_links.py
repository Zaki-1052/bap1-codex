#!/usr/bin/env python
# research/investigations/perturbation_rna/normal_links.py
"""Assess independent, donor-based granule maturation signatures in Bap1 RNA."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr
import statsmodels.api as sm

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"
RNA = HERE.parent / "rna/tables"
AUTOSOMES = [f"chr{i}" for i in range(1, 20)]
RNG = np.random.default_rng(86719)
FEATURES = ["P7_diff2_vs_GCP", "P14_defined_vs_diff2", "adult_vs_P14_defined"]


def extra_bap1():
    meta = pd.read_table(RNA / "public_rnaseq_biology.tsv")
    adult_ctrl = meta.loc[meta.stage.eq("adult") & meta.condition.eq("ctrl"), "accession"]
    frame = pd.read_table(RNA / "salmon_adult_adjusted_genes.tsv")
    counts = pd.read_table(RNA / "salmon_adult_adjusted_normalized_counts.tsv")
    base = counts[adult_ctrl].mean(axis=1)
    base.index = counts.gene_id.str.split(".").str[0]
    frame["baseline"] = frame.gene_id_unversioned.map(base)
    frame = frame.rename(columns={"gene_id_unversioned":"gid", "log2FoldChange":"bap1",
                                  "gene_symbol":"symbol", "lfcSE":"se", "padj":"q"})
    frame["length"] = frame.end - frame.start
    frame["block"] = frame.chrom + ":" + ((frame.start+frame.end)//2//5000000).astype(str)
    frame["stage"] = "adult_salmon"
    return frame[["stage","gid","symbol","chrom","start","end","length","block",
                  "baseline","bap1","se","q","biotype"]]


def input_effects():
    effects = pd.read_table(OUT / "bap1_effects.tsv.gz")
    effects = pd.concat([effects, extra_bap1()], ignore_index=True)
    normal = pd.read_table(OUT / "sepp_normal_development.tsv.gz")
    assert not normal.duplicated(["contrast","gid"]).any()
    return effects, normal


def pearson_block_interval(frame):
    """Resample 5Mb blocks to describe conditional uncertainty over genomic loci."""
    x = frame.normal.to_numpy()
    y = frame.bap1.to_numpy()
    stats = pd.DataFrame({"block": frame.block.to_numpy(), "n": 1, "x": x, "y": y,
                          "xx": x*x, "yy": y*y, "xy": x*y}).groupby("block").sum().to_numpy()
    def moments(values):
        n, sx, sy, sx2, sy2, sxy = values.T
        cov = sxy - sx*sy/n
        vx = sx2 - sx*sx/n
        vy = sy2 - sy*sy/n
        return cov/np.sqrt(vx*vy), cov/vx
    selected = RNG.integers(0, len(stats), size=(1000, len(stats)))
    r, slopes = moments(stats[selected].sum(axis=1))
    return (*np.quantile(r, [.025,.975]), *np.quantile(slopes, [.025,.975]))


def normal_correlations(effects, normal):
    correlations = []
    directions = []
    for stage, b in effects.groupby("stage"):
        b = b.loc[b.chrom.isin(AUTOSOMES) & b.bap1.notna() & b.biotype.eq("protein_coding")]
        for contrast, d in normal.groupby("contrast"):
            d = d.rename(columns={"logFC":"normal"})
            frame = b.merge(d, on="gid", validate="one_to_one")
            for min_base in (10,50):
                for min_cpm in (0,1):
                    data = frame[frame.baseline.ge(min_base) &
                                 frame.low_cpm.ge(min_cpm) & frame.high_cpm.ge(min_cpm)]
                    lo, hi, slope_lo, slope_hi = pearson_block_interval(data)
                    r = pearsonr(data.normal,data.bap1).statistic
                    spear = spearmanr(data.normal,data.bap1).statistic
                    slope = np.polyfit(data.normal,data.bap1,1)[0]
                    correlations.append(dict(stage=stage, contrast=contrast,
                        min_bap1_ctrl=min_base, min_cpm_both=min_cpm, n=len(data), pearson=r,
                        pearson_low=lo, pearson_high=hi, spearman=spear,
                        slope=slope,slope_low=slope_lo,slope_high=slope_hi))
                    for normal_direction, filt in [("gain", data.normal.ge(.585)),
                                                   ("loss", data.normal.le(-.585))]:
                        subgroup = data.loc[filt]
                        expected = -1 if normal_direction=="gain" else 1
                        y = expected*subgroup.bap1
                        directions.append(dict(stage=stage, contrast=contrast, direction=normal_direction,
                            min_bap1_ctrl=min_base, min_cpm_both=min_cpm, n=len(subgroup),
                            n_opposite=int(y.gt(0).sum()), n_same=int(y.lt(0).sum()),
                            n_opposite_large=int(y.ge(.25).sum()), n_same_large=int(y.le(-.25).sum()),
                            n_nearzero=int(y.abs().lt(.1).sum()), mean_bap1=subgroup.bap1.mean(),
                            median_bap1=subgroup.bap1.median()))
    return pd.DataFrame(correlations), pd.DataFrame(directions)


def category_design(frame):
    """Categorize baseline length and abundance, retaining nonlinear stratum means."""
    length = pd.qcut(np.log10(frame.length), 10, duplicates="drop")
    baseline = pd.qcut(np.log2(frame.baseline+1), 10, duplicates="drop")
    return pd.concat([pd.get_dummies(length, dtype=float, prefix="length", drop_first=True).reset_index(drop=True),
                      pd.get_dummies(baseline, dtype=float, prefix="baseline", drop_first=True).reset_index(drop=True)],axis=1)


def fixed_set_models(effects, normal):
    published = pd.read_table(OUT/"published_gene_sets.tsv")
    joined = normal.loc[normal.contrast.isin(FEATURES)].pivot(index="gid", columns="contrast", values="logFC")
    assert set(joined.columns)==set(FEATURES)
    out = []
    membership = {(p,d):set(g.gid) for (p,d),g in published.groupby(["panel","direction"])}
    for stage,b in effects.groupby("stage"):
        b = b.loc[b.chrom.isin(AUTOSOMES) & b.bap1.notna() & b.biotype.eq("protein_coding") & b.baseline.ge(10)]
        b = b.merge(joined.dropna(), left_on="gid", right_index=True, validate="one_to_one")
        for panel in published.panel.unique():
            for direction in ("loss","gain"):
                if (panel,direction) not in membership:
                    continue
                genes = membership[(panel,direction)]
                opposite = membership.get((panel,"loss" if direction=="gain" else "gain"), set())
                frame = b.loc[~b.gid.isin(opposite)].reset_index(drop=True)
                selected = frame.gid.isin(genes).astype(int)
                if selected.sum()<5:
                    continue
                # Directly model Bap1 logFC. For each selected set, the same
                # complete-case genes enter both models.
                base = pd.concat([selected.rename("selected"), category_design(frame)],axis=1)
                base = sm.add_constant(base)
                full = base.copy()
                for feature in FEATURES:
                    full[feature] = frame[feature]
                results = {}
                for label,X in (("baseline_length",base),("plus_normal_states",full)):
                    fit = sm.OLS(frame.bap1,X).fit(cov_type="cluster",cov_kwds={"groups":frame.block})
                    low,high=fit.conf_int().loc["selected"]
                    results[label]=fit.params["selected"]
                    out.append(dict(stage=stage,panel=panel,direction=direction,
                                    n_selected=int(selected.sum()),n_other=int((1-selected).sum()),
                                    model=label,selected_minus_other=fit.params["selected"],
                                    ci_low=low,ci_high=high,r2=fit.rsquared))
                # Normal maturation values within each published class, so
                # direction and magnitude are directly inspectable.
                for feature in FEATURES:
                    for key, i in [("selected",selected.eq(1)),("other",selected.eq(0))]:
                        y=frame.loc[i,feature]
                        out.append(dict(stage=stage,panel=panel,direction=direction,
                            n_selected=int(selected.sum()),n_other=int((1-selected).sum()),
                            model=f"{feature}:{key}",selected_minus_other=y.mean(),
                            ci_low=np.nan,ci_high=np.nan,r2=np.nan))
    return pd.DataFrame(out)


def normal_candidates(effects,normal):
    from selected import CANDIDATES
    return effects.loc[effects.symbol.isin(CANDIDATES)].merge(
        normal,on="gid",how="left",validate="many_to_many")


def main():
    effects,normal=input_effects()
    correlations,directions=normal_correlations(effects,normal)
    correlations.to_csv(OUT/"sepp_bap1_correlations.tsv",sep="\t",index=False)
    directions.to_csv(OUT/"sepp_bap1_directions.tsv",sep="\t",index=False)
    fixed_set_models(effects,normal).to_csv(OUT/"sepp_adjusted_published_sets.tsv",sep="\t",index=False)
    normal_candidates(effects,normal).to_csv(OUT/"sepp_bap1_candidates.tsv",sep="\t",index=False)


if __name__=="__main__":
    main()
