#!/usr/bin/env python
# research/investigations/perturbation_rna/power_sensitivity.py
"""Equal-depth and equal-replicate sensitivity of external exon RNA comparisons."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import pearsonr,spearmanr
import statsmodels.api as sm
from normal_links import FEATURES,category_design

HERE=Path(__file__).resolve().parent
OUT=HERE/"results"
PANELS=["etv1","top1_2b","brd4"]
RNG=np.random.default_rng(55017)


def normalize_selected(raw,selected,target):
    # Thin the integer fragment-count totals without replacement. This
    # preserves the original library's relative sampling model.
    values=[]
    for name in selected:
        source=raw[name].to_numpy(dtype=np.int64)
        if source.sum()==target:
            draw=source.copy()
        else:
            assert source.sum()>target
            draw=RNG.multivariate_hypergeometric(source,target)
        assert draw.sum()==target
        values.append(draw)
    return np.column_stack(values)


def main():
    raw=pd.read_table(OUT/"star_counts_primary.tsv.gz",index_col="gene_id")
    raw.index=raw.index.str.split(".").str[0]
    assert raw.index.is_unique
    meta=pd.read_table(OUT/"public_contrast_membership.tsv")
    joint=pd.read_table(OUT/"full_exon_joint_gene_effects.tsv.gz")
    groups={}
    for panel in PANELS:
        sub=meta.loc[meta.contrast.eq(panel)]
        groups[panel]=(sub.loc[sub.condition.eq("control"),"run_accession"].tolist(),
                       sub.loc[sub.condition.eq("perturbed"),"run_accession"].tolist())
        assert min(map(len,groups[panel]))>=6
    all_names=sorted(set(sum((list(a)+list(b) for a,b in groups.values()),[])))
    target=int(raw[all_names].sum(axis=0).min())
    assert target>100000
    common=sorted(set.intersection(*(set(g.gid) for _,g in joint.groupby("stage"))))
    assert len(common)>1000
    indices=raw.index.get_indexer(common)
    assert (indices>=0).all()
    details=[]
    effects=[]
    for iteration in range(100):
        row={"iteration":iteration,"assigned_fragments_per_library":target}
        estimates={}
        subsets={}
        for panel,(control,kd) in groups.items():
            a=RNG.choice(control,6,replace=False).tolist()
            b=RNG.choice(kd,6,replace=False).tolist()
            subsets[panel]=(a,b)
        # Draw each physical library once per iteration, including controls
        # shared between perturbation contrasts.
        selected=sorted({name for a,b in subsets.values() for name in a+b})
        thinned=normalize_selected(raw,selected,target)
        positions={name:i for i,name in enumerate(selected)}
        for panel,(a,b) in subsets.items():
            draw=thinned[:,[positions[name] for name in a+b]]
            # With equal assigned totals, ordinary CPM provides a fixed-depth
            # expression contrast. Keep the same fixed common gene set.
            expr=np.log2(1e6*draw[indices,:]/target+.25)
            effect=expr[:,6:].mean(axis=1)-expr[:,:6].mean(axis=1)
            estimates[panel]=effect
            row[panel+"_control"]=";".join(a)
            row[panel+"_perturbed"]=";".join(b)
        details.append(row)
        effects.append(np.column_stack([estimates[p] for p in PANELS]))
    records=[]
    normal=[name+"_logFC" for name in FEATURES]
    specific=["P7_all_GC_specificity","P14_all_GC_specificity","adult_GC_defined_specificity"]
    for stage,g in joint.groupby("stage"):
        frame=g.set_index("gid").loc[common].reset_index()
        base=category_design(frame)
        for panel in PANELS:
            base[panel+"_baseline"]=np.log2(frame[panel+"_baseline"]+1)
        design=sm.add_constant(pd.concat([base,frame[normal+specific]],axis=1)).to_numpy()
        # Reuse one projection for all repeated effect estimates on the same
        # population. Covariates depend on baseline data, not resampling noise.
        u,singular,_=np.linalg.svd(design,full_matrices=False)
        rank=singular>singular.max()*max(design.shape)*np.finfo(float).eps
        q=u[:,rank]
        outcome=frame.bap1.to_numpy()
        residual_y=outcome-q@(q.T@outcome)
        for iteration,matrix in enumerate(effects):
            residual_x=matrix-q@(q.T@matrix)
            r=[]
            rank=[]
            for j,panel in enumerate(PANELS):
                r.append(pearsonr(residual_y,residual_x[:,j]).statistic)
                rank.append(spearmanr(residual_y,residual_x[:,j]).statistic)
            records.append(dict(stage=stage,iteration=iteration,n_genes=len(frame),
                assigned_fragments_per_library=target,n_ctrl=6,n_kd=6,
                **{panel+"_pearson":value for panel,value in zip(PANELS,r)},
                **{panel+"_spearman":value for panel,value in zip(PANELS,rank)},
                brd4_minus_etv1=r[2]-r[0],etv1_minus_top=r[0]-r[1]))
    pd.DataFrame(records).to_csv(OUT/"full_exon_equal_depth_sensitivity.tsv",sep="\t",index=False)
    pd.DataFrame(details).to_csv(OUT/"full_exon_equal_depth_sample_assignments.tsv",sep="\t",index=False)


if __name__=="__main__":
    main()
