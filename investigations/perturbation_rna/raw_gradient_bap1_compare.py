#!/usr/bin/env python
# research/investigations/perturbation_rna/raw_gradient_bap1_compare.py
"""Compare exact same-definition Bap1 and public FANS intronic RNA gradients."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import pearsonr,spearmanr
from aggregate_summary import block_resample,rdiff
from body_gradients import aggregate_region,compare
from sample_scores import evaluate

HERE=Path(__file__).resolve().parent
OUT=HERE/"results"
LAB=HERE.parent/"long_genes/results"
RNA=HERE.parent/"rna/tables"
PANELS=("etv1","top1_2b")


def load_bap1():
    parent=pd.read_table(LAB/"gradient_genes.tsv.gz").set_index("gid")
    meta=pd.read_table(RNA/"public_rnaseq_biology.tsv").query("stage=='adult'").copy()
    meta["sample"]=meta.public_name
    meta["pair"]=meta.public_name.str.extract(r"(\d+)$").astype(int)
    for _,g in meta.groupby("pair"):
        assert len(g)==2 and g.condition.nunique()==2
        assert all(g[x].nunique()==1 for x in ("age_days","sex","birth_date","collection_date"))
    raw=pd.read_table(LAB/"intron_pairs_sense.tsv.gz")
    samples=meta.public_name.tolist()
    first=raw.loc[raw.decile.isin([0,1,2])].groupby("gid")[samples].sum()
    last=raw.loc[raw.decile.isin([7,8,9])].groupby("gid")[samples].sum()
    common=first.index.intersection(last.index)
    ratio=np.log2(last.loc[common]+.5)-np.log2(first.loc[common]+.5)
    mutant=meta.loc[meta.condition.eq("mut"),"public_name"]
    ctrl=meta.loc[meta.condition.eq("ctrl"),"public_name"]
    computed=ratio[mutant].mean(axis=1)-ratio[ctrl].mean(axis=1)
    check=parent.loc[common].dropna(subset=["intronic_ratio"])
    assert np.allclose(computed.loc[check.index],check.intronic_ratio,atol=1e-6)
    return parent,ratio,meta


def load_external():
    ann=pd.read_table(OUT/"reference_intronic_decile_annotation.tsv.gz").set_index("GeneID")
    mat=pd.read_table(OUT/"reference_intronic_deciles_sense.tsv.gz",index_col="GeneID")
    ann=ann.loc[mat.index]
    first,_=aggregate_region(mat,ann,[0,1,2])
    last,_=aggregate_region(mat,ann,[7,8,9])
    ids=first.index.intersection(last.index)
    ratio=np.log2(last.loc[ids]+.5)-np.log2(first.loc[ids]+.5)
    detail=pd.read_table(OUT/"raw_fans_gene_gradients.tsv.gz")
    meta=pd.read_table(OUT/"public_contrast_membership.tsv")
    return detail,ratio,meta


def main():
    bap1,b_ratio,b_meta=load_bap1()
    external,external_ratio,meta=load_external()
    present=[panel for panel in PANELS if panel in set(external.contrast)]
    if not present and "etv1_provisional" in set(external.contrast):
        present=["etv1_provisional"]
    if not present:
        raise RuntimeError("No complete external FANS gradient contrast")
    data=bap1.loc[bap1.main.eq(True)&bap1.measured.eq(True)].copy()
    source_fields=["intronic_ratio","intronic_total","intronic_first","intronic_last","measured"]
    for panel in present:
        ext=external.loc[external.contrast.eq(panel)].set_index("gid")
        ext=ext[source_fields].rename(columns=lambda key:panel+"_"+key)
        data=data.merge(ext,left_index=True,right_index=True,validate="one_to_one")
        data=data.loc[data[panel+"_measured"].eq(True)]
    data["block"]=data.chrom+":"+((data.start+data.end)//2//5000000).astype(str)
    data.to_csv(OUT/"raw_fans_bap1_gradient_common.tsv.gz",sep="\t")
    rows=[]
    sample_results=[]
    subsets={"all":np.ones(len(data),dtype=bool),"Brd":data.panel.eq("Brd"),
             "Etv":data.panel.eq("Etv"),"Etv_up":data.panel.eq("Etv_up"),
             "other":data.panel.eq("other"),
             "bap1_down":data.log2FoldChange.le(-.5),"bap1_up":data.log2FoldChange.ge(.5)}
    for label,mask in subsets.items():
        g=data.loc[mask]
        if len(g)<5:
            continue
        b_score=b_ratio.loc[g.index].mean(axis=0)
        stats=evaluate(b_score,b_meta)
        stats["effect"]=stats.pop("mut_minus_ctrl")
        stats["n_control"]=int(b_meta.condition.eq("ctrl").sum())
        stats["n_perturbed"]=int(b_meta.condition.eq("mut").sum())
        sample_results.append(dict(group=label,panel="Bap1",n=len(g),**stats))
        for panel in present:
            pmeta=meta.loc[meta.contrast.eq(panel)]
            control=pmeta.loc[pmeta.condition.eq("control"),"run_accession"]
            pert=pmeta.loc[pmeta.condition.eq("perturbed"),"run_accession"]
            score=external_ratio.loc[g.index].mean(axis=0)
            sample_results.append(dict(group=label,panel=panel,n=len(g),
                **compare(score[pert],score[control])))
            for measure in ("intronic_ratio","intronic_total","intronic_first","intronic_last"):
                x=g[measure];y=g[panel+"_"+measure]
                vals=g.loc[np.isfinite(x)&np.isfinite(y)]
                if len(vals)<5:
                    continue
                observed=pearsonr(vals[measure],vals[panel+"_"+measure]).statistic
                lo,hi=block_resample(vals,[measure,panel+"_"+measure],
                                    lambda matrix:np.corrcoef(matrix.T)[0,1])
                rows.append(dict(group=label,panel=panel,measure=measure,n=len(vals),
                    pearson=observed,ci_low=lo,ci_high=hi,
                    spearman=spearmanr(vals[measure],vals[panel+"_"+measure]).statistic))
        if len(present)==2:
            for measure in ("intronic_ratio","intronic_total"):
                cols=[measure,present[0]+"_"+measure,present[1]+"_"+measure]
                subset=g.dropna(subset=cols)
                if len(subset)<5:
                    continue
                r=pearsonr(subset[cols[0]],subset[cols[1]]).statistic-pearsonr(subset[cols[0]],subset[cols[2]]).statistic
                lo,hi=block_resample(subset,cols,rdiff)
                rows.append(dict(group=label,panel=present[0]+"_minus_"+present[1],
                    measure=measure,n=len(subset),pearson=r,ci_low=lo,ci_high=hi))
    pd.DataFrame(rows).to_csv(OUT/"raw_fans_bap1_gradient_correlations.tsv",sep="\t",index=False)
    pd.DataFrame(sample_results).to_csv(OUT/"raw_fans_bap1_gradient_library_scores.tsv",sep="\t",index=False)


if __name__=="__main__":
    main()
