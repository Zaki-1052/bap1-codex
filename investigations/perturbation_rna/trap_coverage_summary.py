#!/usr/bin/env python
# research/investigations/perturbation_rna/trap_coverage_summary.py
"""Released sync-TRAP aggregate exon signals and comparison with FANS and Bap1."""
from pathlib import Path
import itertools
import numpy as np
import pandas as pd
from scipy.stats import pearsonr,spearmanr
import statsmodels.api as sm
from coverage_contrasts import pairing,concordance
from aggregate_summary import block_resample,rdiff
from normal_links import input_effects,FEATURES,category_design
from sample_scores import library_inputs,evaluate
from normal_scores import adult_salmon_libraries

HERE=Path(__file__).resolve().parent
OUT=HERE/"results"
COVERAGE=OUT/"coverage"
TRACKS={
    "ctrl":"GSE339044_RNAseq_TRAP_IVEd8_ctrl",
    "brd4":"GSE339044_RNAseq_TRAP_IVEd8_brd4-sg1-2",
    "d4":"GSE339044_RNAseq_TRAP_CD1-IVEd4_ctrl",
    "d8":"GSE339044_RNAseq_TRAP_CD1-IVEd8_ctrl"
}

def construct():
    annotation=pd.read_table(OUT/"coverage_gene_annotation.tsv.gz")
    matrices={}
    for label,name in TRACKS.items():
        if not (COVERAGE/f"{name}.json").is_file():
            raise RuntimeError(f"Missing released track {label}")
        d=pd.read_table(COVERAGE/f"{name}.tsv.gz")
        matrices[label]=d.pivot(index="gene_id",columns="feature",values="mean_signal")
    brd4=pairing(matrices["ctrl"],matrices["brd4"],annotation)
    normal=pairing(matrices["d4"],matrices["d8"],annotation)
    brd4.to_csv(OUT/"coverage_brd4_vs_trap_ctrl.tsv.gz",sep="\t",index=False)
    normal.to_csv(OUT/"coverage_trap_normal_d8_vs_d4.tsv.gz",sep="\t",index=False)
    pd.DataFrame(concordance(brd4,"brd4")).to_csv(OUT/"coverage_trap_brd4_published_agreement.tsv",sep="\t",index=False)
    selected=pd.read_table(OUT/"zhao_published_normal_genes.tsv")
    joined=normal.merge(selected,left_on="gene_id_unversioned",right_on="gid",validate="one_to_many")
    records=[]
    for measure in ("exon_union","full_body"):
        h=joined.loc[joined["ctrl_"+measure].ge(1)&joined.published_effect.notna()]
        r=pearsonr(h.published_effect,h[f"lfc_{measure}_pc1_median_centered"]).statistic
        records.append(dict(measure=measure,n=len(h),pearson=r,
            spearman=spearmanr(h.published_effect,h[f"lfc_{measure}_pc1_median_centered"]).statistic,
            sign_agreement=float((np.sign(h.published_effect)==np.sign(h[f"lfc_{measure}_pc1_median_centered"])).mean())))
    pd.DataFrame(records).to_csv(OUT/"coverage_trap_normal_published_agreement.tsv",sep="\t",index=False)
    return brd4,normal

def main():
    brd4,normal=construct()
    fans=pd.read_table(OUT/"coverage_common_fans_effects.tsv.gz")
    fields={"ctrl_exon_union":"baseline","lfc_exon_union_pc1_median_centered":"exon",
            "lfc_full_body_pc1_median_centered":"body"}
    common=fans.copy()
    for label,frame in [("brd4",brd4),("normalTRAP",normal)]:
        columns={"gene_id_unversioned":"gid",**{key:f"{label}_{name}" for key,name in fields.items()}}
        common=common.merge(frame[list(columns)].rename(columns=columns),on="gid",validate="one_to_one")
    common=common.rename(columns={"etv1_lfc_exon_union_pc1_median_centered":"etv1_exon",
                                  "top1_2b_lfc_exon_union_pc1_median_centered":"top1_2b_exon",
                                  "control_set_diff_lfc_exon_union_pc1_median_centered":"control_set_diff_exon"})
    common.to_csv(OUT/"coverage_cross_assay_common.tsv.gz",sep="\t",index=False)
    selected_features=["etv1_exon","top1_2b_exon","brd4_exon","normalTRAP_exon"]
    start_features=["etv1_ctrl_exon_union","top1_2b_ctrl_exon_union","brd4_baseline","normalTRAP_baseline"]
    effects,_=input_effects()
    ref=pd.read_table(OUT/"sepp_gene_reference.tsv.gz")
    normal_fields=[name+"_logFC" for name in FEATURES]
    spec=["P7_all_GC_specificity","P14_all_GC_specificity","adult_GC_defined_specificity"]
    associations=[]
    sample_results=[]
    for stage,b in effects.groupby("stage"):
        frame=common.merge(b[["gid","bap1","baseline"]],on="gid",validate="one_to_one")
        frame=frame.merge(ref[["gid",*normal_fields,*spec]],on="gid",validate="one_to_one")
        eligible=frame.biotype.eq("protein_coding")&frame.bap1.notna()&frame.baseline.ge(10)
        for min_signal in (1,5):
            for clean in (False,True):
                for long_only in (False,True):
                    measured=(frame[start_features]>=min_signal).all(axis=1)
                    select=eligible&measured&(~frame.overlap_other_gene if clean else True)&(
                        frame.length.ge(100000) if long_only else True)
                    data=frame.loc[select].dropna(subset=selected_features).reset_index(drop=True)
                    for label in ("unadjusted","partial_normal_and_specificity","partial_plus_trap_development"):
                        if label=="partial_plus_trap_development" and (min_signal!=1 or clean or long_only):
                            continue
                        selected_now=selected_features[:-1] if label=="partial_plus_trap_development" else selected_features
                        if label!="unadjusted":
                            data=data.dropna(subset=normal_fields+spec).reset_index(drop=True)
                            base=category_design(data)
                            for key in start_features:
                                base[key]=np.log2(data[key]+1)
                            covariates=normal_fields+spec+(["normalTRAP_exon"] if label=="partial_plus_trap_development" else [])
                            design=sm.add_constant(pd.concat([base,data[covariates]],axis=1))
                            terms=["bap1",*selected_now]
                            residual=data[terms]-design.to_numpy()@np.linalg.lstsq(
                                design,data[terms],rcond=None)[0]
                            residual["block"]=data.block
                            values=residual
                        else:
                            values=data
                        for key in selected_now:
                            a=values.bap1;b=values[key]
                            associations.append(dict(stage=stage,min_signal=min_signal,exclude_overlaps=clean,
                                long_only=long_only,model=label,panel=key,n=len(values),
                                pearson=pearsonr(a,b).statistic,spearman=spearmanr(a,b).statistic))
                        pairs=[("brd4_exon","etv1_exon"),("etv1_exon","top1_2b_exon")]
                        if "normalTRAP_exon" in selected_now:
                            pairs.append(("brd4_exon","normalTRAP_exon"))
                        for a,b in pairs:
                            diff=pearsonr(values.bap1,values[a]).statistic-pearsonr(values.bap1,values[b]).statistic
                            low,high=block_resample(values,["bap1",a,b],rdiff)
                            associations.append(dict(stage=stage,min_signal=min_signal,exclude_overlaps=clean,
                                long_only=long_only,model=label,panel=a+"_minus_"+b,n=len(values),
                                pearson=diff,spearman=np.nan,ci_low=low,ci_high=high))
                        if min_signal==1 and not clean and not long_only and label!="unadjusted":
                            counts,meta=adult_salmon_libraries() if stage=="adult_salmon" else library_inputs(stage)
                            data.index=data.gid
                            values.index=data.gid
                            ids=data.index.intersection(counts.index)
                            logcounts=np.log2(counts.loc[ids]+1)
                            scores={}
                            for panel in selected_now:
                                w=values.loc[ids,panel]
                                w=w-w.mean()
                                w=w/w.abs().sum()
                                score=logcounts.T@w
                                scores[panel]=score
                                sample_results.append(dict(stage=stage,model=label,panel=panel,n_genes=len(ids),
                                    **evaluate(score,meta)))
                            for a,b in pairs:
                                sample_results.append(dict(stage=stage,model=label,panel=a+"_minus_"+b,n_genes=len(ids),
                                    **evaluate(scores[a]-scores[b],meta)))
    pd.DataFrame(associations).to_csv(OUT/"coverage_cross_assay_bap1_correlations.tsv",sep="\t",index=False)
    pd.DataFrame(sample_results).to_csv(OUT/"coverage_cross_assay_bap1_library_signatures.tsv",sep="\t",index=False)


if __name__=="__main__":
    main()
