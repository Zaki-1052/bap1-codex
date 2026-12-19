#!/usr/bin/env python
# research/investigations/perturbation_rna/length_matched.py
"""Long-versus-short RNA contrasts on a common expression-balanced gene set."""
from pathlib import Path
import numpy as np
import pandas as pd
from normal_links import input_effects,FEATURES
from sample_scores import library_inputs,evaluate
from normal_scores import adult_salmon_libraries

HERE=Path(__file__).resolve().parent
OUT=HERE/"results"

def main():
    coverage=pd.read_table(OUT/"coverage_common_fans_effects.tsv.gz")
    starts=["etv1_ctrl_exon_union","top1_2b_ctrl_exon_union"]
    terms=["etv1_lfc_exon_union_pc1_median_centered","top1_2b_lfc_exon_union_pc1_median_centered",
           "etv1_lfc_intron_only_pc1_median_centered","top1_2b_lfc_intron_only_pc1_median_centered",
           "etv1_lfc_full_body_pc1_median_centered","top1_2b_lfc_full_body_pc1_median_centered"]
    ref=pd.read_table(OUT/"sepp_gene_reference.tsv.gz")
    specificity=["P14_all_GC_specificity","adult_GC_defined_specificity"]
    normal=["P14_defined_vs_diff2_logFC","adult_vs_P14_defined_logFC"]
    effects,_=input_effects()
    rows=[]
    models=[]
    for stage,b in effects.groupby("stage"):
        frame=coverage.merge(b[["gid","bap1","baseline"]],on="gid",validate="one_to_one")
        frame=frame.merge(ref[["gid",*specificity,*normal]],on="gid",validate="one_to_one")
        counts,meta=adult_salmon_libraries() if stage=="adult_salmon" else library_inputs(stage)
        frame=frame.loc[frame.gid.isin(counts.index)&frame.biotype.eq("protein_coding")&
              frame.bap1.notna()&frame.baseline.ge(10)&(frame[starts]>=1).all(axis=1)].dropna(subset=terms).copy()
        for clean in (False,True):
            data=frame.loc[~frame.overlap_other_gene if clean else np.ones(len(frame),dtype=bool)].copy()
            for matching in ("expression","expression_and_state"):
                data["bap1_bin"]=pd.qcut(data.baseline,4,labels=False)
                data["etv1_bin"]=pd.qcut(data[starts[0]],4,labels=False)
                data["top_bin"]=pd.qcut(data[starts[1]],4,labels=False)
                strata=["bap1_bin","etv1_bin","top_bin"]
                if matching=="expression_and_state":
                    field="adult_GC_defined_specificity" if stage.startswith("adult") else "P14_all_GC_specificity"
                    trajectory="adult_vs_P14_defined_logFC" if stage.startswith("adult") else "P14_defined_vs_diff2_logFC"
                    data["spec_bin"]=pd.qcut(data[field],3,labels=False,duplicates="drop")
                    data["normal_bin"]=pd.qcut(data[trajectory],3,labels=False,duplicates="drop")
                    strata.extend(["spec_bin","normal_bin"])
                for long_min in (100000,300000):
                    diffs=[]
                    balanced_scores=[]
                    n_short=n_long=total_weight=0
                    for _,g in data.groupby(strata,observed=True):
                        a=g.loc[g.length.ge(long_min)]
                        b=g.loc[g.length.lt(25000)]
                        weight=min(len(a),len(b))
                        if weight==0:
                            continue
                        n_short+=len(b);n_long+=len(a);total_weight+=weight
                        diffs.append((weight,a[["bap1",*terms]].mean()-b[["bap1",*terms]].mean()))
                        score=np.log2(counts.loc[a.gid]+1).mean(axis=0)-np.log2(counts.loc[b.gid]+1).mean(axis=0)
                        balanced_scores.append((weight,score))
                    if total_weight==0:
                        continue
                    result=sum(weight*value for weight,value in diffs)/total_weight
                    score=sum(weight*value for weight,value in balanced_scores)/total_weight
                    rows.append(dict(stage=stage,matching=matching,long_min=long_min,exclude_overlaps=clean,
                                     n_long=n_long,n_short=n_short,common_weight=total_weight,**result.to_dict()))
                    models.append(dict(stage=stage,matching=matching,long_min=long_min,exclude_overlaps=clean,
                                      n_long=n_long,n_short=n_short,common_weight=total_weight,**evaluate(score,meta)))
    pd.DataFrame(rows).to_csv(OUT/"coverage_length_matched_contrasts.tsv",sep="\t",index=False)
    pd.DataFrame(models).to_csv(OUT/"coverage_length_matched_bap1_library_models.tsv",sep="\t",index=False)


if __name__=="__main__":
    main()
