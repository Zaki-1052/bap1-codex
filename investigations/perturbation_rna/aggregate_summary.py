#!/usr/bin/env python
# research/investigations/perturbation_rna/aggregate_summary.py
"""Same-gene direct comparisons of aggregate Etv1 and Top1/Top2b FANS signals."""
from pathlib import Path
import itertools
import numpy as np
import pandas as pd
from scipy.stats import pearsonr,spearmanr
import statsmodels.api as sm
from coverage_contrasts import load_tracks,pairing
from normal_links import input_effects, FEATURES, category_design

HERE=Path(__file__).resolve().parent
OUT=HERE/"results"
RNG=np.random.default_rng(67291)
PRIMARY={"etv1":"ctrl_1","top1_2b":"ctrl_2"}
MEASURES=("exon_union","intron_only","full_body")

def block_resample(frame,cols,metric):
    block_groups=[g[cols].to_numpy() for _,g in frame.groupby("block",sort=False)]
    n=len(block_groups)
    values=[]
    for _ in range(1000):
        selected=RNG.integers(0,n,n)
        matrix=np.concatenate([block_groups[i] for i in selected])
        values.append(metric(matrix))
    return np.quantile(values,[.025,.975])

def pair_corr(frame, a,b):
    vals=frame[[a,b]].to_numpy()
    return pearsonr(vals[:,0],vals[:,1]).statistic,spearmanr(vals[:,0],vals[:,1]).statistic

def rdiff(matrix):
    x,y,z=matrix.T
    return np.corrcoef(x,y)[0,1]-np.corrcoef(x,z)[0,1]

def get_pair_tables():
    data={}
    for panel,ctrl in PRIMARY.items():
        data[panel]=pd.read_table(OUT/f"coverage_{panel}_vs_{ctrl}.tsv.gz")
    tracks=load_tracks()
    annotation=pd.read_table(OUT/"coverage_gene_annotation.tsv.gz")
    data["control_set_diff"]=pairing(tracks["ctrl_1"],tracks["ctrl_2"],annotation)
    return data

def common():
    tables=get_pair_tables()
    keep=["gene_id_unversioned","gene_symbol","chrom","start","end","biotype","overlap_other_gene"]
    frame=tables["etv1"][keep].copy().rename(columns={"gene_id_unversioned":"gid","gene_symbol":"symbol"})
    assert frame.gid.is_unique
    fields=["ctrl_exon_union","ctrl_intron_only","ctrl_body5p_intronic","ctrl_body3p_intronic",
            "intronic_gradient_pc0","intronic_gradient_pc1","body_gradient_pc0"]+[
        f"lfc_{measure}_{pc}_median_centered" for measure in MEASURES for pc in ("pc0","pc1")]
    for panel,table in tables.items():
        x=table[["gene_id_unversioned",*fields]].rename(columns={"gene_id_unversioned":"gid",
                         **{x:f"{panel}_{x}" for x in fields}})
        frame=frame.merge(x,on="gid",validate="one_to_one")
    frame["length"]=frame.end-frame.start
    frame["block"]=frame.chrom+":"+((frame.start+frame.end)//2//5000000).astype(str)
    return frame

def compare_gradient(frame):
    data=frame.loc[frame.biotype.eq("protein_coding")&frame.length.ge(100000)].copy()
    rows=[]
    for threshold in (.1,1,5):
        cols=["etv1_ctrl_body5p_intronic","etv1_ctrl_body3p_intronic",
              "top1_2b_ctrl_body5p_intronic","top1_2b_ctrl_body3p_intronic"]
        eligible=(data[cols]>=threshold).all(axis=1)
        for clean in (False,True):
            g=data.loc[eligible&(~data.overlap_other_gene if clean else True)].dropna(
                subset=["etv1_intronic_gradient_pc0","top1_2b_intronic_gradient_pc0"])
            e=g.etv1_intronic_gradient_pc0
            t=g.top1_2b_intronic_gradient_pc0
            difference=e-t
            low,high=block_resample(g,["etv1_intronic_gradient_pc0","top1_2b_intronic_gradient_pc0"],
                                    lambda x:np.mean(x[:,0]-x[:,1]))
            rows.append(dict(threshold=threshold,exclude_overlaps=clean,n=len(g),
                 etv1_mean=e.mean(),top_mean=t.mean(),etv1_median=e.median(),top_median=t.median(),
                 etv1_minus_top_mean=difference.mean(),ci_low=low,ci_high=high,
                 etv1_gradient_negative=int(e.lt(0).sum()),top_gradient_negative=int(t.lt(0).sum()),
                 pearson=pearsonr(e,t).statistic))
    return pd.DataFrame(rows)

def direct_bap1(frame):
    effects,normal=input_effects()
    ref=pd.read_table(OUT/"sepp_gene_reference.tsv.gz")
    normal_cols=[f"{name}_logFC" for name in FEATURES]
    spec_cols=["adult_GC_defined_specificity","P14_all_GC_specificity","P7_all_GC_specificity"]
    rows=[]
    bins=[]
    for stage,b in effects.groupby("stage"):
        b=b[["gid","bap1","baseline"]]
        joined=frame.merge(b,on="gid",validate="one_to_one")
        joined=joined.merge(ref[["gid",*normal_cols,*spec_cols]],on="gid",how="left",validate="one_to_one")
        eligible=joined.biotype.eq("protein_coding")&joined.bap1.notna()&joined.baseline.ge(10)
        for feature in MEASURES:
            ec=f"etv1_lfc_{feature}_pc1_median_centered"
            tc=f"top1_2b_lfc_{feature}_pc1_median_centered"
            cc=f"control_set_diff_lfc_{feature}_pc1_median_centered"
            for threshold in (1,5):
                measured=joined.etv1_ctrl_exon_union.ge(threshold)&joined.top1_2b_ctrl_exon_union.ge(threshold)
                for clean in (False,True):
                    for length_group in ("all",">=100kb"):
                        g=joined.loc[eligible&measured&(~joined.overlap_other_gene if clean else True)&
                          (joined.length.ge(100000) if length_group!="all" else True)].dropna(subset=[ec,tc,cc])
                        if len(g)<10:
                            continue
                        e,r_e=pair_corr(g,"bap1",ec); t,r_t=pair_corr(g,"bap1",tc); c,r_c=pair_corr(g,"bap1",cc)
                        low,high=block_resample(g,["bap1",ec,tc],rdiff)
                        rows.append(dict(stage=stage,measure=feature,threshold=threshold,exclude_overlaps=clean,
                            length_group=length_group,model="unadjusted",n=len(g),
                            etv1_pearson=e,top_pearson=t,control_diff_pearson=c,
                            etv1_spearman=r_e,top_spearman=r_t,control_diff_spearman=r_c,
                            difference=e-t,ci_low=low,ci_high=high))
                        if threshold!=1 or clean or length_group!="all":
                            continue
                        # Adjust on a shared complete-case population: length,
                        # both external control signals, Bap1 baseline, normal
                        # granule development and specificity.
                        a=g.dropna(subset=normal_cols+spec_cols).reset_index(drop=True)
                        base=category_design(a)
                        for x in ("etv1_ctrl_exon_union","top1_2b_ctrl_exon_union"):
                            base[x]=np.log2(a[x]+1)
                        all_features=pd.concat([base,a[normal_cols+spec_cols]],axis=1)
                        X=sm.add_constant(all_features)
                        residual=a[["bap1",ec,tc,cc]].copy()
                        residual= residual - X.to_numpy()@np.linalg.lstsq(X,residual,rcond=None)[0]
                        residual["block"]=a.block
                        e,r_e=pair_corr(residual,"bap1",ec); t,r_t=pair_corr(residual,"bap1",tc); c,r_c=pair_corr(residual,"bap1",cc)
                        low,high=block_resample(residual,["bap1",ec,tc],rdiff)
                        rows.append(dict(stage=stage,measure=feature,threshold=threshold,exclude_overlaps=clean,
                            length_group=length_group,model="partial_normal_and_specificity",n=len(a),
                            etv1_pearson=e,top_pearson=t,control_diff_pearson=c,
                            etv1_spearman=r_e,top_spearman=r_t,control_diff_spearman=r_c,
                            difference=e-t,ci_low=low,ci_high=high))
                        # Report direct short-versus-long effects matched within
                        # joint starting Bap1 and external expression quartiles.
                        if feature!="full_body":
                            continue
                        a["span_group"]=pd.cut(a.length,[0,25000,100000,300000,np.inf],right=False,
                                               labels=["<25kb","25–100kb","100–300kb",">=300kb"])
                        a["baseline_bin"]=pd.qcut(a.baseline,4,labels=False)
                        a["etv1_bin"]=pd.qcut(a.etv1_ctrl_exon_union,4,labels=False)
                        a["top_bin"]=pd.qcut(a.top1_2b_ctrl_exon_union,4,labels=False)
                        for key,block in a.groupby(["baseline_bin","etv1_bin","top_bin","span_group"],observed=True):
                            if len(block)<3:
                                continue
                            bins.append(dict(stage=stage,baseline_bin=key[0],etv1_bin=key[1],top_bin=key[2],
                                span_group=key[3],n=len(block),mean_bap1=block.bap1.mean(),
                                mean_etv1=block[ec].mean(),mean_top=block[tc].mean()))
    return pd.DataFrame(rows),pd.DataFrame(bins)

def main():
    frame=common()
    frame.to_csv(OUT/"coverage_common_fans_effects.tsv.gz",sep="\t",index=False)
    compare_gradient(frame).to_csv(OUT/"coverage_gradient_direct.tsv",sep="\t",index=False)
    links,bins=direct_bap1(frame)
    links.to_csv(OUT/"coverage_bap1_direct_comparison.tsv",sep="\t",index=False)
    bins.to_csv(OUT/"coverage_common_length_bins.tsv",sep="\t",index=False)


if __name__=="__main__":
    main()
