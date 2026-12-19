#!/usr/bin/env python
# research/investigations/perturbation_rna/core_pooled_normal.py
"""Condition the independently counted core RNA contrasts on released normal TRAP RNA."""
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.api as sm
from normal_links import FEATURES,category_design
from full_effects import residualized,library_scores,predict_holdout
from raw_joint_robustness import moments

HERE=Path(__file__).resolve().parent
OUT=HERE/"results"
PANELS=("etv1","top1_2b","brd4")


def main():
    source=pd.read_table(OUT/"full_exon_joint_gene_effects.tsv.gz")
    assert set(PANELS).issubset(source.columns)
    track=pd.read_table(OUT/"coverage_cross_assay_common.tsv.gz",usecols=["gid","normalTRAP_baseline","normalTRAP_exon"])
    selected=set(pd.read_table(OUT/"published_gene_sets_verified.tsv").gid)
    source=source.merge(track,on="gid",validate="many_to_one")
    source=source.loc[source.normalTRAP_baseline.ge(1)&source.normalTRAP_exon.notna()].copy()
    normal=[name+"_logFC" for name in FEATURES]
    specificity=["P7_all_GC_specificity","P14_all_GC_specificity","adult_GC_defined_specificity"]
    results=[];prediction=[];weights={}
    for stage,data in source.groupby("stage"):
        for population,mask in (("all",np.ones(len(data),dtype=bool)),("outside_selected",~data.gid.isin(selected)),
                                 ("long_genes",data.length.ge(100000))):
            frame=data.loc[mask].reset_index(drop=True)
            base=category_design(frame)
            for panel in PANELS:
                base[panel+"_baseline"]=np.log2(frame[panel+"_baseline"]+1)
            base["normalTRAP_baseline"]=np.log2(frame.normalTRAP_baseline+1)
            ordinary=sm.add_constant(pd.concat([base,frame[normal+specificity]],axis=1))
            augmented=pd.concat([ordinary,frame[["normalTRAP_exon"]]],axis=1)
            for model,design in (("normal_specificity",ordinary),("plus_pooled_normal_TRAP",augmented)):
                values=residualized(frame,["bap1",*PANELS],design)
                for result in moments(values,list(PANELS)):
                    results.append(dict(stage=stage,population=population,model=model,n=len(frame),**result))
                if population=="long_genes":
                    continue
                values["stage"]=stage;values["gid"]=frame.gid
                weights.setdefault((population,model),[]).append(values)
                views=[("context",design)]+[("context_plus_"+name,pd.concat([design,frame[[name]]],axis=1)) for name in PANELS]
                for fit,x in views:
                    _,r2=predict_holdout(x,frame.bap1,frame.chrom)
                    prediction.append(dict(stage=stage,population=population,model=model,fit=fit,n=len(frame),heldout_r2=r2))
    pd.DataFrame(results).to_csv(OUT/"core_pooled_normal_correlations.tsv",sep="\t",index=False)
    pd.DataFrame(prediction).to_csv(OUT/"core_pooled_normal_prediction.tsv",sep="\t",index=False)
    tables=[[],[],[]]
    for (population,model),blocks in weights.items():
        for rows,table in zip(tables,library_scores(pd.concat(blocks,ignore_index=True),PANELS,OUT/"public_de")):
            rows.append(table.assign(population=population,model=model))
    for part,name in zip(tables,("bap1_library","external_library","external_direct")):
        pd.concat(part,ignore_index=True).to_csv(OUT/f"core_pooled_normal_{name}.tsv",sep="\t",index=False)


if __name__=="__main__":
    main()
