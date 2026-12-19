#!/usr/bin/env python
# research/investigations/perturbation_rna/aggregate_robustness.py
"""Assess whether pooled RNA similarity extends beyond originally selected genes."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import pearsonr,spearmanr
import statsmodels.api as sm
from normal_links import input_effects,FEATURES,category_design
from full_effects import predict_holdout
from aggregate_summary import block_resample,rdiff

HERE=Path(__file__).resolve().parent
OUT=HERE/"results"
PANELS=["etv1_exon","top1_2b_exon","brd4_exon"]
PUBLISHER={"etv1_exon":"etv1","top1_2b_exon":"top1_2b","brd4_exon":"brd4"}
NORMAL=[name+"_logFC" for name in FEATURES]
SPEC=["P7_all_GC_specificity","P14_all_GC_specificity","adult_GC_defined_specificity"]
START=["etv1_ctrl_exon_union","top1_2b_ctrl_exon_union","brd4_baseline","normalTRAP_baseline"]


def design(frame):
    base=category_design(frame)
    for name in START:
        base[name]=np.log2(frame[name]+1)
    return sm.add_constant(pd.concat([base,frame[NORMAL+SPEC+["normalTRAP_exon"]]],axis=1))


def residual(frame):
    x=design(frame).to_numpy()
    y=frame[["bap1",*PANELS]]
    values=y-x@np.linalg.lstsq(x,y,rcond=None)[0]
    values["block"]=frame.block
    return values


def main():
    common=pd.read_table(OUT/"coverage_cross_assay_common.tsv.gz")
    effects,_=input_effects()
    ref=pd.read_table(OUT/"sepp_gene_reference.tsv.gz")
    selected=pd.read_table(OUT/"published_gene_sets_verified.tsv")
    selected=selected.loc[selected.panel_type.eq("supplement_table3")]
    memberships={panel:set(selected.loc[selected.panel.eq(source),"gid"]) for panel,source in PUBLISHER.items()}
    union=set().union(*memberships.values())
    rrows=[];covrows=[];deciles=[];predictions=[]
    for stage,b in effects.groupby("stage"):
        frame=common.merge(b[["gid","bap1","q","baseline"]],on="gid",validate="one_to_one")
        frame=frame.merge(ref[["gid",*NORMAL,*SPEC]],on="gid",validate="one_to_one")
        eligible=frame.biotype.eq("protein_coding")&frame.bap1.notna()&frame.baseline.ge(10)
        eligible &= (frame[START]>=1).all(axis=1)
        full=frame.loc[eligible].dropna(subset=NORMAL+SPEC+PANELS+["normalTRAP_exon"]).reset_index(drop=True)
        for subset,mask in [("all",np.ones(len(full),dtype=bool)),
                            ("outside_all_published_selected",~full.gid.isin(union)),
                            ("outside_bap1_large",full.bap1.abs().lt(.5)),
                            ("outside_bap1_significant",~full.q.lt(.05))]:
            data=full.loc[mask].reset_index(drop=True)
            vals=residual(data)
            for panel in PANELS:
                a=vals.bap1;b=vals[panel]
                # Winsorization assesses influence of a small number of
                # extreme estimated gene responses.
                w_a=a.clip(a.quantile(.01),a.quantile(.99))
                w_b=b.clip(b.quantile(.01),b.quantile(.99))
                rrows.append(dict(stage=stage,subset=subset,panel=panel,n=len(vals),
                    pearson=pearsonr(a,b).statistic,spearman=spearmanr(a,b).statistic,
                    winsorized_pearson=pearsonr(w_a,w_b).statistic))
            for a,b in [("brd4_exon","etv1_exon"),("etv1_exon","top1_2b_exon")]:
                lo,hi=block_resample(vals,["bap1",a,b],rdiff)
                rrows.append(dict(stage=stage,subset=subset,panel=a+"_minus_"+b,n=len(vals),
                     pearson=pearsonr(vals.bap1,vals[a]).statistic-pearsonr(vals.bap1,vals[b]).statistic,
                    ci_low=lo,ci_high=hi))
        vals=residual(full)
        for panel in PANELS:
            products=vals.bap1*vals[panel]
            total=products.sum()
            for label,mask in [("published_selected",full.gid.isin(memberships[panel])),
                               ("published_not_selected",~full.gid.isin(memberships[panel])),
                               ("large_Bap1_effect",full.bap1.abs().ge(.5)),
                               ("small_Bap1_effect",full.bap1.abs().lt(.5))]:
                value=products[mask].sum()
                covrows.append(dict(stage=stage,panel=panel,set=label,n=int(mask.sum()),
                    covariance_contribution=value/len(vals),total_covariance=total/len(vals),
                    fraction_net_covariance=value/total if total!=0 else np.nan))
            bins=pd.qcut(vals[panel],10,labels=False,duplicates="drop")
            for decile,g in full.groupby(bins):
                q=vals.loc[g.index]
                deciles.append(dict(stage=stage,panel=panel,decile=int(decile),n=len(g),
                    external_residual_mean=q[panel].mean(),Bap1_residual_mean=q.bap1.mean(),
                    mean_Bap1_lfc=g.bap1.mean(),median_Bap1_lfc=g.bap1.median(),
                    n_Bap1_downlarge=int(g.bap1.le(-.25).sum()),n_Bap1_uplarge=int(g.bap1.ge(.25).sum()),
                    n_Bap1_down_q05=int((g.bap1.lt(0)&g.q.lt(.05)).sum()),
                    n_Bap1_up_q05=int((g.bap1.gt(0)&g.q.lt(.05)).sum())))
        base=design(full)
        models=[("baseline_normal_specificity",base)]
        models.extend((panel,pd.concat([base,full[[panel]]],axis=1)) for panel in PANELS)
        models.append(("all_perturbations",pd.concat([base,full[PANELS]],axis=1)))
        for name,X in models:
            y,r2=predict_holdout(X,full.bap1,full.chrom)
            predictions.append(dict(stage=stage,model=name,n=len(full),heldout_r2=r2,
                heldout_pearson=pearsonr(full.bap1,y).statistic))
    pd.DataFrame(rrows).to_csv(OUT/"coverage_cross_assay_robustness.tsv",sep="\t",index=False)
    pd.DataFrame(covrows).to_csv(OUT/"coverage_cross_assay_covariance_contributions.tsv",sep="\t",index=False)
    pd.DataFrame(deciles).to_csv(OUT/"coverage_cross_assay_effect_deciles.tsv",sep="\t",index=False)
    pd.DataFrame(predictions).to_csv(OUT/"coverage_cross_assay_heldout_prediction.tsv",sep="\t",index=False)


if __name__=="__main__":
    main()
