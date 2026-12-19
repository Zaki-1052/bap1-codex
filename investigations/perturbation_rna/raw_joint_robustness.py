#!/usr/bin/env python
# research/investigations/perturbation_rna/raw_joint_robustness.py
"""Unselected raw external RNA associations after excluding original selected genes."""
from pathlib import Path
import argparse
import itertools
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import pearsonr
from normal_links import FEATURES,category_design
from full_effects import residualized,predict_holdout,library_scores

OUT=Path(__file__).resolve().parent/"results"
RNG=np.random.default_rng(54537)
PRIMARY=("etv1","top1_2b","brd4")


def moments(values,names):
    fields=["bap1",*names]
    k=len(fields)
    blocks=[]
    for _,g in values.groupby("block",sort=False):
        x=g[fields].to_numpy(dtype=float)
        blocks.append(np.r_[len(x),x.sum(axis=0),(x.T@x).ravel()])
    blocks=np.array(blocks)
    def corr(x):
        n=x[:,0,None,None]; sums=x[:,1:k+1]
        covariance=x[:,k+1:].reshape(-1,k,k)-(sums[:,:,None]*sums[:,None,:])/n
        variance=np.diagonal(covariance,axis1=1,axis2=2)
        return covariance[:,0,1:]/np.sqrt(variance[:,[0]]*variance[:,1:])
    point=corr(blocks.sum(axis=0)[None,:])[0]
    np.testing.assert_allclose(point,np.corrcoef(values[fields].to_numpy(),rowvar=False)[0,1:],atol=1e-8)
    draw=RNG.integers(0,len(blocks),(1000,len(blocks)))
    result=corr(blocks[draw].sum(axis=1))
    rows=[]
    for j,name in enumerate(names):
        lo,hi=np.quantile(result[:,j],[.025,.975])
        rows.append(dict(panel=name,pearson=point[j],lo=lo,hi=hi))
    for j,i in itertools.combinations(range(len(names)),2):
        lo,hi=np.quantile(result[:,j]-result[:,i],[.025,.975])
        rows.append(dict(panel=names[j]+"_minus_"+names[i],pearson=point[j]-point[i],lo=lo,hi=hi))
    return rows


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--measure",choices=["exon","body","introns"],required=True)
    parser.add_argument("--include-trap-development",action="store_true")
    args=parser.parse_args()
    tag=args.measure+("_with_trap_development" if args.include_trap_development else "")
    directory=OUT/("public_de" if args.measure=="exon" else "public_de_"+args.measure)
    source=pd.read_table(OUT/f"full_{tag}_joint_gene_effects.tsv.gz")
    panels=[name for name in PRIMARY if name in source.columns]
    assert len(panels)>=2
    selected=set(pd.read_table(OUT/"published_gene_sets_verified.tsv").gid)
    annotation=pd.read_table(OUT/"coverage_gene_annotation.tsv.gz")[["gene_id_unversioned","overlap_other_gene"]].rename(
        columns={"gene_id_unversioned":"gid"})
    source=source.merge(annotation,on="gid",validate="many_to_one")
    source["selected"]=source.gid.isin(selected)
    normal=[name+"_logFC" for name in FEATURES]
    specificity=["P7_all_GC_specificity","P14_all_GC_specificity","adult_GC_defined_specificity"]
    if args.include_trap_development:
        normal+= ["normalTRAP"]
    results=[]; predictions=[]; weights={}
    for stage,all_data in source.groupby("stage"):
        masks={"all":np.ones(len(all_data),dtype=bool),"outside_selected":~all_data.selected,
               "outside_selected_nonoverlap":~all_data.selected&~all_data.overlap_other_gene,
               "long_genes":all_data.length.ge(100000)}
        for label,mask in masks.items():
            frame=all_data.loc[mask].reset_index(drop=True)
            base=category_design(frame)
            for panel in panels:
                base[panel+"_baseline"]=np.log2(frame[panel+"_baseline"]+1)
            if args.include_trap_development:
                base["normalTRAP_baseline"]=np.log2(frame.normalTRAP_baseline+1)
            x=sm.add_constant(pd.concat([base,frame[normal+specificity]],axis=1))
            values=residualized(frame,["bap1",*panels],x)
            for row in moments(values,panels):
                results.append(dict(stage=stage,population=label,n=len(frame),**row))
            # Winsorize both outcome and external residuals to describe tail sensitivity.
            if label=="all":
                clipped=values.copy()
                fields=["bap1",*panels]
                clipped[fields]=clipped[fields].clip(clipped[fields].quantile(.01),clipped[fields].quantile(.99),axis=1)
                for row in moments(clipped,panels):
                    results.append(dict(stage=stage,population="all_winsorized",n=len(frame),**row))
            if label not in ("all","outside_selected"):
                continue
            values["gid"]=frame.gid;values["stage"]=stage
            weights.setdefault(label,[]).append(values)
            models=[("context",x)]+[("context_plus_"+name,pd.concat([x,frame[[name]]],axis=1)) for name in panels]
            for model,design in models:
                pred,r2=predict_holdout(design,frame.bap1,frame.chrom)
                predictions.append(dict(stage=stage,population=label,model=model,n=len(frame),heldout_r2=r2,
                                        heldout_pearson=pearsonr(frame.bap1,pred).statistic))
    pd.DataFrame(results).to_csv(OUT/f"raw_{tag}_robust_correlations.tsv",sep="\t",index=False)
    pd.DataFrame(predictions).to_csv(OUT/f"raw_{tag}_robust_prediction.tsv",sep="\t",index=False)
    tables=[[],[],[]]
    for label,blocks in weights.items():
        for part,table in zip(tables,library_scores(pd.concat(blocks,ignore_index=True),panels,directory)):
            part.append(table.assign(population=label))
    for part,label in zip(tables,("bap1_library","external_library","external_direct")):
        pd.concat(part,ignore_index=True).to_csv(OUT/f"raw_{tag}_robust_{label}.tsv",sep="\t",index=False)


if __name__=="__main__":
    main()
