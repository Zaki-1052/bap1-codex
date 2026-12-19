#!/usr/bin/env python
# research/investigations/perturbation_rna/provisional_etv1.py
"""Same-gene comparison of provisional raw Etv1 RNA and its released pooled coverage."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from scipy.stats import pearsonr,spearmanr
import statsmodels.api as sm
from normal_links import input_effects,AUTOSOMES,FEATURES,category_design
from full_effects import residualized,norm_weight,external_score_estimate
from sample_scores import library_inputs,evaluate
from normal_scores import adult_salmon_libraries

HERE=Path(__file__).resolve().parent
OUT=HERE/"results"
RNG=np.random.default_rng(2886)
MEASURES={"exon":"exon_union","body":"full_body","introns":"intron_only"}


def block_intervals(frame, names):
    fields=["bap1",*names]
    values=frame[fields+["block"]]
    dimension=len(fields)
    moments=[]
    for _,g in values.groupby("block",sort=False):
        x=g[fields].to_numpy(dtype=float)
        moments.append(np.r_[len(x),x.sum(axis=0),(x.T@x).ravel()])
    moments=np.array(moments)
    def correlate(x):
        count=x[:,0,None,None];summed=x[:,1:dimension+1]
        product=x[:,dimension+1:].reshape(-1,dimension,dimension)
        cov=product-(summed[:,:,None]*summed[:,None,:])/count
        vars=np.diagonal(cov,axis1=1,axis2=2)
        return cov[:,0,1:]/np.sqrt(vars[:,[0]]*vars[:,1:])
    check=correlate(moments.sum(axis=0)[None,:])[0]
    np.testing.assert_allclose(check,np.corrcoef(frame[fields].to_numpy(),rowvar=False)[0,1:],atol=1e-8)
    draw=RNG.integers(0,len(moments),size=(1000,len(moments)))
    result=correlate(moments[draw].sum(axis=1))
    intervals={name:tuple(np.quantile(result[:,j],[.025,.975])) for j,name in enumerate(names)}
    for a,b in [("raw","pooled")]+([("nominal_block","raw")] if "nominal_block" in names else []):
        intervals[a+"_minus_"+b]=tuple(np.quantile(result[:,names.index(a)]-result[:,names.index(b)],[.025,.975]))
    return intervals


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--include-nominal-block",action="store_true")
    args=parser.parse_args()
    effects,_=input_effects()
    ref=pd.read_table(OUT/"sepp_gene_reference.tsv.gz")
    pooled=pd.read_table(OUT/"coverage_etv1_vs_ctrl_1.tsv.gz")
    selected=pd.read_table(OUT/"published_gene_sets_verified.tsv")
    selected=set(selected.gid)
    normal=[f"{x}_logFC" for x in FEATURES]
    specificity=["P7_all_GC_specificity","P14_all_GC_specificity","adult_GC_defined_specificity"]
    membership=pd.read_table(OUT/"public_contrast_membership_provisional.tsv")
    panel="etv1_provisional"
    membership=membership.loc[membership.contrast.eq(panel)].set_index("run_accession")
    names=["raw","pooled"]+( ["nominal_block"] if args.include_nominal_block else [])
    rows=[]
    scores=[]
    weights=[]
    common=[]
    for measure,feature in MEASURES.items():
        directory=OUT/("public_de" if measure=="exon" else "public_de_"+measure)
        raw=pd.read_table(directory/f"{panel}_effects.tsv.gz")
        raw["gid"]=raw.gene_id.str.split(".").str[0]
        raw=raw[["gid","logFC","control_CPM"]].rename(columns={"logFC":"raw","control_CPM":"raw_start"})
        feature_pooled=pooled[["gene_id_unversioned",f"ctrl_{feature}",f"lfc_{feature}_pc1_median_centered"]].rename(
            columns={"gene_id_unversioned":"gid",f"ctrl_{feature}":"pooled_start",f"lfc_{feature}_pc1_median_centered":"pooled"})
        external=raw.merge(feature_pooled,on="gid",validate="one_to_one")
        if args.include_nominal_block:
            alternative=pd.read_table(OUT/(directory.name+"_nominal_block")/f"{panel}_effects.tsv.gz")
            alternative["gid"]=alternative.gene_id.str.split(".").str[0]
            external=external.merge(alternative[["gid","logFC"]].rename(columns={"logFC":"nominal_block"}),
                                    on="gid",validate="one_to_one")
        for stage,bap in effects.groupby("stage"):
            frame=bap.loc[bap.chrom.isin(AUTOSOMES)&bap.biotype.eq("protein_coding")&bap.baseline.ge(10)&bap.bap1.notna()].merge(
                external,on="gid",validate="one_to_one").merge(ref[["gid",*normal,*specificity]],on="gid",validate="one_to_one")
            frame=frame.loc[frame.raw_start.ge(1)&frame.pooled_start.ge(1)].dropna(subset=[*normal,*specificity,*names]).reset_index(drop=True)
            print(measure,stage,"common genes",len(frame),flush=True)
            common.append(frame.assign(measure=measure))
            for label,block in (("all",frame), ("outside_selected",frame.loc[~frame.gid.isin(selected)].reset_index(drop=True)),
                      (">=100kb",frame.loc[frame.length.ge(100000)].reset_index(drop=True))):
                base=category_design(block)
                base["raw_start"]=np.log2(block.raw_start+1)
                base["pooled_start"]=np.log2(block.pooled_start+1)
                base=sm.add_constant(base)
                data=block[["bap1",*names,"block"]].copy()
                design=pd.concat([base,block[normal+specificity]],axis=1)
                for model,values in (("unadjusted",data),("baseline_length",residualized(data,["bap1",*names],base)),
                                     ("normal_specificity",residualized(data,["bap1",*names],design))):
                    intervals=block_intervals(values,names)
                    for name in names:
                        r=pearsonr(values.bap1,values[name]).statistic
                        low,high=intervals[name]
                        rows.append(dict(stage=stage,measure=measure,population=label,model=model,effect=name,
                            n=len(values),pearson=r,lo=low,hi=high,spearman=spearmanr(values.bap1,values[name]).statistic))
                    for a,b in [("raw","pooled")]+([("nominal_block","raw")] if args.include_nominal_block else []):
                        r=pearsonr(values.bap1,values[a]).statistic-pearsonr(values.bap1,values[b]).statistic
                        low,high=intervals[a+"_minus_"+b]
                        rows.append(dict(stage=stage,measure=measure,population=label,model=model,effect=a+"_minus_"+b,
                            n=len(values),pearson=r,lo=low,hi=high))
                    if model!="normal_specificity" or label!="all":
                        continue
                    values=values.assign(gid=block.gid,stage=stage,measure=measure)
                    weights.append(values)
                    by_gene=values.set_index("gid")
                    lab,meta=adult_salmon_libraries() if stage=="adult_salmon" else library_inputs(stage)
                    ids=by_gene.index.intersection(lab.index)
                    for name in names:
                        weight=norm_weight(by_gene.loc[ids,name])
                        score=np.log2(lab.loc[ids]+1).T@weight
                        scores.append(dict(stage=stage,measure=measure,study="Bap1",name=name,n=len(ids),**evaluate(score,meta)))
                    x=pd.read_table(directory/f"{panel}_logCPM.tsv.gz")
                    x["gid"]=x.gene_id.str.split(".").str[0]
                    x=x.set_index("gid").drop(columns="gene_id")
                    ids=by_gene.index.intersection(x.index)
                    score=x.loc[ids].T@norm_weight(by_gene.loc[ids,"bap1"])
                    group=membership.loc[score.index]
                    stat=external_score_estimate(score.to_numpy(),group)
                    scores.append(dict(stage=stage,measure=measure,study="Etv1",name="Bap1_residual",n=len(ids),**stat))
    suffix="_with_nominal_block" if args.include_nominal_block else ""
    pd.DataFrame(rows).to_csv(OUT/f"provisional_etv1_common_models{suffix}.tsv",sep="\t",index=False)
    pd.DataFrame(scores).to_csv(OUT/f"provisional_etv1_library_scores{suffix}.tsv",sep="\t",index=False)
    pd.concat(weights,ignore_index=True).to_csv(OUT/f"provisional_etv1_residual_weights{suffix}.tsv.gz",sep="\t",index=False)
    pd.concat(common,ignore_index=True).to_csv(OUT/f"provisional_etv1_common_genes{suffix}.tsv.gz",sep="\t",index=False)


if __name__=="__main__":
    main()
