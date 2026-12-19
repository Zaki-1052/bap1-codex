#!/usr/bin/env python
# research/investigations/perturbation_rna/core_library_sensitivity.py
"""Preserve core biological-library scores and check individual-library influence."""
from pathlib import Path
import itertools
import numpy as np
import pandas as pd
from scipy.stats import pearsonr
import statsmodels.api as sm
from normal_links import FEATURES,category_design
from full_effects import norm_weight,residualized
from sample_scores import library_inputs
from normal_scores import adult_salmon_libraries

HERE=Path(__file__).resolve().parent
OUT=HERE/"results"
PANELS=("etv1","top1_2b","brd4")


def main():
    source=pd.read_table(OUT/"full_exon_joint_gene_effects.tsv.gz")
    membership=pd.read_table(OUT/"public_contrast_membership.tsv")
    raw={}
    groups={}
    for panel in PANELS:
        values=pd.read_table(OUT/"public_de"/f"{panel}_logCPM.tsv.gz")
        values["gid"]=values.gene_id.str.split(".").str[0]
        raw[panel]=values.set_index("gid").drop(columns="gene_id")
        groups[panel]=membership.loc[membership.contrast.eq(panel)].set_index("run_accession").loc[raw[panel].columns]
    normal=[name+"_logFC" for name in FEATURES]
    specificity=["P7_all_GC_specificity","P14_all_GC_specificity","adult_GC_defined_specificity"]
    detailed=[];effects=[];scores=[]
    for stage,frame in source.groupby("stage"):
        frame=frame.reset_index(drop=True)
        base=category_design(frame)
        for panel in PANELS:
            base[panel+"_baseline"]=np.log2(frame[panel+"_baseline"]+1)
        x=sm.add_constant(pd.concat([base,frame[normal+specificity]],axis=1))
        original_matrices={panel:raw[panel].loc[frame.gid] for panel in PANELS}
        # Library scores use the edgeR fitted effect residuals as in full_effects.py.
        weight=residualized(frame,["bap1",*PANELS],x).set_index(frame.gid)
        for panel in PANELS:
            group=groups[panel]
            control=group.index[group.condition.eq("control")].tolist()
            perturbed=group.index[group.condition.eq("perturbed")].tolist()
            matrix=original_matrices[panel]
            signature=matrix.T@norm_weight(weight.bap1)
            for accession,value in signature.items():
                row=group.loc[accession]
                scores.append(dict(stage=stage,study="external",panel=panel,sample=accession,
                    condition=row.condition,rep=row.rep,n_genes=len(frame),score=value))
        # The reciprocal library scores in the Bap1 biological samples.
        counts,meta=adult_salmon_libraries() if stage=="adult_salmon" else library_inputs(stage)
        ids=weight.index.intersection(counts.index)
        values=np.log2(counts.loc[ids]+1)
        for panel in PANELS:
            score=values.T@norm_weight(weight.loc[ids,panel])
            details=meta.set_index("sample")
            for sample,value in score.items():
                row=details.loc[sample]
                scores.append(dict(stage=stage,study="Bap1",panel=panel,sample=sample,
                    condition="perturbed" if row.condition=="mut" else "control",rep=np.nan,n_genes=len(ids),score=value))
        # For each external panel, compare all-sample arithmetic mean logCPM
        # effects with leave-one-library-out versions using identical genes and
        # fixed normal-context design. This checks biological-library leverage
        # without fitting a different dispersion model in each 17-library subset.
        b=frame.bap1.to_numpy()
        design=x.to_numpy(dtype=float)
        u,singular,_=np.linalg.svd(design,full_matrices=False)
        valid=singular>singular.max()*max(design.shape)*np.finfo(float).eps
        q=u[:,valid]
        def residual(value):
            return value-q@(q.T@value)
        y=residual(b)
        complete={}
        leave={}
        for panel in PANELS:
            group=groups[panel]
            controls=group.index[group.condition.eq("control")].tolist()
            treated=group.index[group.condition.eq("perturbed")].tolist()
            data=original_matrices[panel]
            calculate=lambda a,b:residual((data[a].mean(axis=1)-data[b].mean(axis=1)).to_numpy())
            full=calculate(treated,controls)
            complete[panel]=pearsonr(y,full).statistic
            samples={}
            for sample in data.columns:
                a=[name for name in treated if name!=sample]
                b=[name for name in controls if name!=sample]
                samples[sample]=pearsonr(y,calculate(a,b)).statistic
            leave[panel]=samples
            for sample,value in samples.items():
                detailed.append(dict(stage=stage,panel=panel,omitted_sample=sample,
                    omitted_condition=group.loc[sample,"condition"],pearson=value,n_genes=len(frame),complete_pearson=complete[panel]))
            effects.append(dict(stage=stage,comparison=panel,complete=complete[panel],min_leaveout=min(samples.values()),
                                max_leaveout=max(samples.values()),n_genes=len(frame)))
        for a,b in itertools.combinations(PANELS,2):
            # Omit the same physical shared control from both panels when it
            # is present in both; otherwise vary only the affected contrast.
            omissions=set(leave[a])|set(leave[b])
            differences={sample:leave[a].get(sample,complete[a])-leave[b].get(sample,complete[b]) for sample in omissions}
            for sample,value in differences.items():
                detailed.append(dict(stage=stage,panel=a+"_minus_"+b,omitted_sample=sample,omitted_condition="one physical library",
                    pearson=value,n_genes=len(frame),complete_pearson=complete[a]-complete[b]))
            effects.append(dict(stage=stage,comparison=a+"_minus_"+b,complete=complete[a]-complete[b],
                min_leaveout=min(differences.values()),max_leaveout=max(differences.values()),n_genes=len(frame)))
    pd.DataFrame(scores).to_csv(OUT/"core_library_scores.tsv",sep="\t",index=False)
    pd.DataFrame(detailed).to_csv(OUT/"core_leaveone_library_detail.tsv",sep="\t",index=False)
    pd.DataFrame(effects).to_csv(OUT/"core_leaveone_library_summary.tsv",sep="\t",index=False)


if __name__=="__main__":
    main()
