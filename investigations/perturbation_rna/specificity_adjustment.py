#!/usr/bin/env python
# research/investigations/perturbation_rna/specificity_adjustment.py
"""Evaluate maturation and granule specificity as explanations of RNA panel overlap."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
import statsmodels.api as sm
from normal_links import input_effects, category_design, FEATURES, AUTOSOMES
from sample_scores import library_inputs, evaluate
from normal_scores import adult_salmon_libraries

HERE=Path(__file__).resolve().parent
OUT=HERE/"results"


def join_inputs(suffix):
    effects,normal=input_effects()
    normal=normal.loc[normal.contrast.isin(FEATURES)].pivot(index="gid",columns="contrast",values="logFC")
    wide=pd.read_table(OUT/"sepp_gene_reference.tsv.gz")
    fields=["adult_GC_defined_specificity","adult_GC_defined_mean_gc_cpm",
            "P7_all_GC_specificity","P7_all_GC_mean_gc_cpm",
            "P14_all_GC_specificity","P14_all_GC_mean_gc_cpm"]
    spec=wide[["gid",*fields]]
    source=effects.merge(normal,on="gid",how="inner",validate="many_to_one")
    source=source.merge(spec,on="gid",how="inner",validate="many_to_one")
    panels=pd.read_table(OUT/f"published_gene_sets{suffix}.tsv")
    membership={(panel,direction):set(g.gid) for (panel,direction),g in panels.groupby(["panel","direction"])}
    return source,membership,fields


def covariates(frame,stage):
    columns=["adult_GC_defined_specificity","adult_GC_defined_mean_gc_cpm"] if stage.startswith("adult") else [
        "P7_all_GC_specificity","P7_all_GC_mean_gc_cpm","P14_all_GC_specificity","P14_all_GC_mean_gc_cpm"]
    base=category_design(frame)
    normal=frame[FEATURES].copy()
    specific=pd.DataFrame(index=frame.index)
    for field in columns:
        value=frame[field]
        if field.endswith("cpm"):
            value=np.log2(value+1)
        # Allow a nonlinear cell-specificity or expression response.
        cat=pd.qcut(value,5,duplicates="drop")
        dummy=pd.get_dummies(cat,drop_first=True,prefix=field,dtype=float)
        specific=pd.concat([specific,dummy],axis=1)
    return base,normal,specific


def fit_models(frame,stage,label,a,b):
    subset=frame.loc[frame.gid.isin(a|b)].reset_index(drop=True)
    is_a=subset.gid.isin(a).astype(float)
    if min(is_a.sum(),len(is_a)-is_a.sum())<5:
        return []
    assert not a.intersection(b)
    base,normal,specific=covariates(subset,stage)
    first=pd.concat([is_a.rename("panel_A"),base],axis=1)
    records=[]
    models=[("baseline_length",first),("plus_normal",pd.concat([first,normal],axis=1)),
            ("plus_specificity",pd.concat([first,specific],axis=1)),
            ("plus_normal_specificity",pd.concat([first,normal,specific],axis=1))]
    for model,X in models:
        X=sm.add_constant(X)
        fit=sm.OLS(subset.bap1,X).fit(cov_type="cluster",cov_kwds={"groups":subset.block})
        low,high=fit.conf_int().loc["panel_A"]
        records.append(dict(stage=stage,contrast=label,model=model,n_a=int(is_a.sum()),
            n_b=int(len(is_a)-is_a.sum()),effect_A_minus_B=fit.params["panel_A"],
            ci_low=low,ci_high=high,r2=fit.rsquared,
            design_rank=fit.model.rank,n_columns=X.shape[1],
            mean_A=subset.loc[is_a.eq(1),"bap1"].mean(),mean_B=subset.loc[is_a.eq(0),"bap1"].mean()))
    return records


def matching_score(frame,logcounts,a,b,stage,matching):
    first=frame.index.intersection(a)
    second=frame.index.intersection(b)
    if min(len(first),len(second))<5:
        return None
    if matching=="unmatched":
        return logcounts.loc[first].mean(axis=0)-logcounts.loc[second].mean(axis=0),len(first),len(second),len(first),len(second),np.nan
    # Marginal distributions of gene-level covariates are balanced by using
    # identical weights on joint cells where both gene panels have observations.
    frame=frame.copy()
    frame["length_q"]=pd.qcut(np.log10(frame.length),4,labels=False)
    frame["expr_q"]=pd.qcut(np.log2(frame.baseline),4,labels=False)
    strata=["length_q","expr_q"]
    if matching=="plus_normal_specificity":
        col="adult_GC_defined_specificity" if stage.startswith("adult") else "P14_all_GC_specificity"
        frame["specificity_q"]=pd.qcut(frame[col],3,duplicates="drop",labels=False)
        trend="adult_vs_P14_defined" if stage.startswith("adult") else "P14_defined_vs_diff2"
        frame["normal_q"]=pd.qcut(frame[trend],3,duplicates="drop",labels=False)
        strata.extend(["specificity_q","normal_q"])
    n_a=n_b=total=0
    score_sum=None
    for _,g in frame.groupby(strata):
        x=g.index.intersection(first)
        y=g.index.intersection(second)
        weight=min(len(x),len(y))
        if weight==0:
            continue
        contrast=logcounts.loc[x].mean(axis=0)-logcounts.loc[y].mean(axis=0)
        score_sum=contrast*weight if score_sum is None else score_sum+contrast*weight
        n_a+=len(x)
        n_b+=len(y)
        total+=weight
    if total==0:
        return None
    return score_sum/total,len(first),len(second),n_a,n_b,total


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--suffix",default="")
    args=parser.parse_args()
    suffix="_"+args.suffix if args.suffix else ""
    effects, membership, fields=join_inputs(suffix)
    gene_models=[]
    sample_models=[]
    sample_scores=[]
    for stage,frame in effects.groupby("stage"):
        frame=frame.loc[frame.chrom.isin(AUTOSOMES)&frame.bap1.notna()&frame.biotype.eq("protein_coding")&
                        frame.baseline.ge(10)].dropna(subset=[*FEATURES,*fields]).copy()
        all_ids=set(frame.gid)
        contrasts={}
        for (panel,direction),genes in membership.items():
            opposite=membership.get((panel,"gain" if direction=="loss" else "loss"),set())
            contrasts[f"{panel}_{direction}_vs_other"]=(genes&all_ids, all_ids-genes-opposite)
        a=membership[("etv1","loss")]
        b=membership[("brd4","loss")]
        contrasts["brd4_loss_only_minus_etv1_loss_only"]=(b-a,a-b)
        contrasts["brd4_long_loss_minus_etv1_long_loss"]=(
            membership[("brd4_loss","loss")]-membership[("etv1_loss","loss")],
            membership[("etv1_loss","loss")]-membership[("brd4_loss","loss")])
        contrasts["both_brd4_etv1_loss_vs_neither"]=(a&b,all_ids-a-b)
        c=membership[("top1_2b","loss")]
        contrasts["etv1_loss_only_minus_top_loss_only"]=(a-c,c-a)
        for label,(a,b) in contrasts.items():
            gene_models.extend(fit_models(frame,stage,label,a,b))
        counts,meta=adult_salmon_libraries() if stage=="adult_salmon" else library_inputs(stage)
        eligible=frame.set_index("gid")
        eligible=eligible.loc[eligible.index.intersection(counts.index)].copy()
        logcounts=np.log2(counts.loc[eligible.index]+1)
        # Library-level sensitivity after conditioning on external state and
        # specificity. A different common-support population may be needed.
        direct=["brd4_loss_only_minus_etv1_loss_only","brd4_long_loss_minus_etv1_long_loss",
                "both_brd4_etv1_loss_vs_neither","etv1_loss_only_minus_top_loss_only"]
        for panel in ("etv1","brd4","top1_2b"):
            contrasts[f"{panel}_gain_minus_loss"]=(membership[(panel,"gain")],membership[(panel,"loss")])
            direct.append(f"{panel}_gain_minus_loss")
        for label in direct:
            a,b=contrasts[label]
            for matching in ("unmatched","length_expression","plus_normal_specificity"):
                item=matching_score(eligible,logcounts,a,b,stage,matching)
                if item is None:
                    continue
                score,n_a,n_b,used_a,used_b,total_weight=item
                sample_models.append(dict(stage=stage,contrast=label,matching=matching,
                    initial_a=n_a,initial_b=n_b,used_a=used_a,used_b=used_b,total_common_stratum_weight=total_weight,**evaluate(score,meta)))
                for sample,value in score.items():
                    sample_scores.append(dict(stage=stage,contrast=label,matching=matching,
                                              sample=sample,score=value))
    pd.DataFrame(gene_models).to_csv(OUT/f"specificity_adjusted_gene_models{suffix}.tsv",sep="\t",index=False)
    pd.DataFrame(sample_models).to_csv(OUT/f"specificity_adjusted_library_models{suffix}.tsv",sep="\t",index=False)
    pd.DataFrame(sample_scores).to_csv(OUT/f"specificity_adjusted_library_scores{suffix}.tsv",sep="\t",index=False)


if __name__=="__main__":
    main()
