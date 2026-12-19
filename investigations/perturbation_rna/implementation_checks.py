#!/usr/bin/env python
# research/investigations/perturbation_rna/implementation_checks.py
"""Small deterministic implementation checks. Synthetic values are not research results."""
from pathlib import Path
import numpy as np
import pandas as pd
from assemble_counts import match_panel, ZHAO, RNA, OUT
from body_gradients import aggregate_region,compare

RNG=np.random.default_rng(7449)


def fingerprint_test():
    """The exact published residual fingerprint should recover a known embedded subset."""
    pub=pd.read_table(ZHAO/"perturbed_transcripts.tsv.gz")
    tx=pd.read_table(RNA/"gencode_vM10_transcript_gene.tsv")
    tx["tx"]=tx.transcript_id.str.split(".").str[0]
    tx["annotated_n_tx"]=tx.gene_id.map(tx.groupby("gene_id").size())
    g=pub.loc[pub.perturbation.eq("etv1")].merge(tx,on="tx",validate="many_to_one")
    control=[f"ctrl{i}" for i in range(1,7)]
    treated=[f"perturbed{i}" for i in range(1,7)]
    values=g.groupby("gene_id")[control+treated].mean()
    raw_control=[f"embedded_ctrl{i}" for i in range(1,7)]
    random_control=[f"unrelated_ctrl{i}" for i in range(7,13)]
    raw_treated=[f"embedded_etv1_{i}" for i in range(1,7)]
    raw=values[control+treated].copy()+3
    raw.columns=raw_control+raw_treated
    for label in random_control:
        raw[label]=values[control].mean(axis=1)+3+RNG.normal(0,1,len(values))
    qc=pd.DataFrame(dict(run_accession=raw_control+random_control+raw_treated,
                         condition=["ctrl"]*12+["etv1"]*6,assay=["FANS"]*18,
                         rep=list(range(1,13))+list(range(1,7))))
    summary,matches,effects=match_panel("etv1",raw,pub,tx,qc,"all_genes")
    assert summary["controls"].split(";")==raw_control
    assert summary["treated"].split(";")==raw_treated
    assert np.isclose(summary["mean_control_corr"],1.0)
    expected=values[treated].mean(axis=1)-values[control].mean(axis=1)
    expected=expected.loc[effects.gene_id]
    assert np.allclose(effects.reprocessed_log_cpm_effect,expected.to_numpy())
    # Published edgeR LFC is not exactly the arithmetic logCPM difference.
    assert summary["effect_pearson"]>.95
    print("Synthetic embedded publisher fingerprint recovered exactly across all 924 six-control subsets")


def decile_test():
    counts=pd.DataFrame({"ctrl1":[3,6,7],"ctrl2":[4,8,10],"kd1":[5,10,13],"kd2":[6,12,16]},index=["A_0","A_1","A_8"])
    annotation=pd.DataFrame({"gid":["A"]*3,"decile":[0,1,8],"length":[1000,2000,3000]},index=counts.index)
    first,length=aggregate_region(counts,annotation,[0,1,2])
    assert first.loc["A","ctrl1"]==9 and length.loc["A"]==3000
    last,length_last=aggregate_region(counts,annotation,[7,8,9])
    assert last.loc["A","kd2"]==16 and length_last.loc["A"]==3000
    result=compare(np.array([1.,2.,3.]),np.array([0.,1.,2.]))
    assert np.isclose(result["effect"],1.0) and result["ci_low"]<1<result["ci_high"]
    print("Synthetic decile aggregation and Welch difference passed")


if __name__=="__main__":
    fingerprint_test()
    decile_test()
