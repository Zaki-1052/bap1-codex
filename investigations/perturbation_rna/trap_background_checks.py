#!/usr/bin/env python
# research/investigations/perturbation_rna/trap_background_checks.py
"""Validate normal sync-TRAP sample identities and test GFP-enriched gene sensitivity."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from scipy.stats import pearsonr,spearmanr
import statsmodels.api as sm
from assemble_counts import residual_correlations
from full_effects import bootstrap_difference,residualized
from normal_links import FEATURES,category_design

HERE=Path(__file__).resolve().parent
OUT=HERE/"results"


def fingerprints():
    normal=pd.read_table(OUT/"zhao_published_normal_transcripts.tsv.gz").dropna(subset=["gid"])
    raw=pd.read_table(OUT/"star_counts_primary.tsv.gz",index_col="gene_id")
    raw.index=raw.index.str.split(".").str[0]
    assert raw.index.is_unique
    log=np.log2(1e6*raw/raw.sum(axis=0)+.25)
    manifest=pd.concat([pd.read_table(OUT/"sample_manifest.tsv"),
                        pd.read_table(OUT/"sample_manifest_background.tsv")],ignore_index=True)
    specs=[]
    for day,gfp_n in (("d4",6),("d8",7)):
        specs.extend([
            (day+"_GFP","TRAP_CD1",day,[f"GFP_{day}_{i}" for i in range(1,gfp_n+1)]),
            (day+"_input","TRAP_background",day+"_input",[f"input_{day}_{i}" for i in range(1,5)]),
            (day+"_noIVE_IP","TRAP_background",day+"_nogfp_IP",[f"IP_{day}_{i}" for i in range(1,4)])
        ])
    results=[]
    for label,assay,condition,columns in specs:
        group=manifest.loc[manifest.assay.eq(assay)&manifest.condition.eq(condition)]
        assert len(group)==len(columns)
        assert set(group.run_accession).issubset(log.columns)
        g=normal.groupby("gid")[columns].mean()
        ids=g.index.intersection(log.index)
        a=g.loc[ids,columns]
        b=log.loc[ids,group.run_accession]
        measured=a.mean(axis=1).gt(-1)&b.mean(axis=1).gt(-1)
        a=a.loc[measured]
        b=b.loc[measured]
        matrix=residual_correlations(a.to_numpy(),b.to_numpy())
        row,col=linear_sum_assignment(-matrix)
        for i,j in zip(row,col):
            results.append(dict(group=label,published=columns[i],run_accession=b.columns[j],
                                n_genes=len(a),residual_correlation=matrix[i,j]))
    pd.DataFrame(results).to_csv(OUT/"trap_normal_background_fingerprints.tsv",sep="\t",index=False)
    result=pd.read_table(OUT/"public_de/trap_d8_vs_d4_effects.tsv.gz")
    result["gid"]=result.gene_id.str.split(".").str[0]
    genes=normal.groupby("gid").normal_d8_minus_d4.mean()
    joined=genes.rename("published").to_frame().merge(result,on="gid",validate="one_to_one")
    summary=pd.DataFrame([dict(n=len(joined),pearson=pearsonr(joined.published,joined.logFC).statistic,
            spearman=spearmanr(joined.published,joined.logFC).statistic,
            sign_agreement=float((np.sign(joined.published)==np.sign(joined.logFC)).mean()))])
    summary.to_csv(OUT/"raw_trap_normal_published_agreement.tsv",sep="\t",index=False)


def enrichment_sensitivity():
    source=pd.read_table(OUT/"full_exon_with_trap_development_joint_gene_effects.tsv.gz")
    ip=pd.read_table(OUT/"public_de/trap_d8_GFP_minus_noIVE_IP_effects.tsv.gz")
    ip["gid"]=ip.gene_id.str.split(".").str[0]
    ip=ip[["gid","logFC","FDR"]].rename(columns={"logFC":"GFP_IP_logFC","FDR":"GFP_IP_q"})
    source=source.merge(ip,on="gid",validate="many_to_one")
    panels=["etv1","top1_2b","brd4"]
    records=[]
    for stage,frame in source.groupby("stage"):
        for group,select in [("all_IP_tested",np.ones(len(frame),dtype=bool)),
                              ("GFP_IP_enriched",frame.GFP_IP_logFC.ge(1)),
                              ("GFP_IP_enriched_q05",frame.GFP_IP_logFC.ge(1)&frame.GFP_IP_q.lt(.05)),
                              ("GFP_IP_not_enriched",frame.GFP_IP_logFC.le(0))]:
            data=frame.loc[select].reset_index(drop=True)
            if len(data)<15:
                continue
            base=category_design(data)
            for panel in panels:
                base[panel+"_baseline"]=np.log2(data[panel+"_baseline"]+1)
            absolute=[f"{x}_logFC" for x in FEATURES]
            specificity=["P7_all_GC_specificity","P14_all_GC_specificity","adult_GC_defined_specificity"]
            adjustment=sm.add_constant(pd.concat([base,data[absolute+specificity+["normalTRAP"]]],axis=1))
            residual=residualized(data,["bap1",*panels],adjustment)
            for panel in panels:
                records.append(dict(stage=stage,group=group,panel=panel,n=len(data),
                                    raw_pearson=pearsonr(data.bap1,data[panel]).statistic,
                                    partial_pearson=pearsonr(residual.bap1,residual[panel]).statistic))
            a,b="brd4","etv1"
            low,high=bootstrap_difference(residual,a,b)
            records.append(dict(stage=stage,group=group,panel=a+"_minus_"+b,n=len(data),
                                raw_pearson=pearsonr(data.bap1,data[a]).statistic-pearsonr(data.bap1,data[b]).statistic,
                                partial_pearson=pearsonr(residual.bap1,residual[a]).statistic-
                                                pearsonr(residual.bap1,residual[b]).statistic,
                                ci_low=low,ci_high=high))
    pd.DataFrame(records).to_csv(OUT/"raw_trap_IP_enriched_sensitivity.tsv",sep="\t",index=False)


if __name__=="__main__":
    fingerprints()
    enrichment_sensitivity()
