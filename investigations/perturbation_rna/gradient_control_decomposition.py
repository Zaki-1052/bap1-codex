#!/usr/bin/env python
# research/investigations/perturbation_rna/gradient_control_decomposition.py
"""Decompose the exact intronic position difference into KD and control group levels."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import pearsonr,spearmanr
from body_gradients import aggregate_region,compare
from shared_control_difference import difference as shared_difference

HERE=Path(__file__).resolve().parent
OUT=HERE/"results"
LAB=HERE.parent/"long_genes/results"
RNA=HERE.parent/"rna/tables"


def main():
    membership=pd.read_table(OUT/"public_contrast_membership_confirmed.tsv")
    a=membership.loc[membership.contrast.eq("etv1")]
    b=membership.loc[membership.contrast.eq("top1_2b")]
    ac=a.loc[a.condition.eq("control"),"run_accession"].tolist()
    at=a.loc[a.condition.eq("perturbed"),"run_accession"].tolist()
    bc=b.loc[b.condition.eq("control"),"run_accession"].tolist()
    bt=b.loc[b.condition.eq("perturbed"),"run_accession"].tolist()
    shared=sorted(set(ac)&set(bc))
    assert len(shared)==2 and len(ac)==len(bc)==len(at)==len(bt)==6
    a_unique=sorted(set(ac)-set(shared)); b_unique=sorted(set(bc)-set(shared))
    common=pd.read_table(OUT/"raw_fans_bap1_gradient_common.tsv.gz")
    parent=pd.read_table(LAB/"gradient_genes.tsv.gz").set_index("gid")
    manifest=pd.read_table(OUT/"sample_manifest.tsv").set_index("run_accession")
    quality=pd.read_table(OUT/"public_alignment_qc.tsv").set_index("run_accession")
    body=pd.read_table(OUT/"body_count_qc.tsv").set_index("run_accession")
    body["opposite_fraction"]=body.intronic_deciles_opposite/body.intronic_deciles_sense
    annotation=pd.read_table(OUT/"reference_intronic_decile_annotation.tsv.gz").set_index("GeneID")
    result=[]; scores=[]; correlations=[]
    for variant,feature,suffix in (("sense","sense",""),("noclip","no_clip_or_insertion","_noclip")):
        count=pd.read_table(OUT/f"reference_intronic_deciles_{feature}.tsv.gz",index_col="GeneID")
        ann=annotation.loc[count.index]
        left,_=aggregate_region(count,ann,[0,1,2]);right,_=aggregate_region(count,ann,[7,8,9])
        external=pd.read_table(OUT/f"raw_fans_gene_gradients{suffix}.tsv.gz")
        for population in ("external_parent_main","Bap1_measured_common"):
            ids=set.intersection(*(set(g.gid) for _,g in external.loc[external.contrast.isin(["etv1","top1_2b"])&
                     external.parent_main&external.measured].groupby("contrast")))
            if population=="Bap1_measured_common":
                ids &= set(common.gid)
            ids=sorted(ids)
            ratio=np.log2(right.loc[ids]+.5)-np.log2(left.loc[ids]+.5)
            score=ratio.mean(axis=0)
            # Direct decomposition uses the same gene weights and the same
            # two shared control scores for every component.
            control=compare(score[a_unique],score[b_unique])
            control={key:(value*len(a_unique)/len(ac) if key in ("effect","ci_low","ci_high") else value)
                     for key,value in control.items()}
            kd=compare(score[at],score[bt])
            direct=shared_difference(score,score,ac,at,bc,bt)
            etv=compare(score[at],score[ac]);top=compare(score[bt],score[bc])
            assert np.isclose(kd["effect"]-control["effect"],direct["effect"])
            assert np.isclose(etv["effect"]-top["effect"],direct["effect"])
            for label,stats in [("control_Etv_minus_Top",control),("KD_Etv_minus_Top",kd),("difference_in_response",direct),
                                ("Etv1_response",etv),("Top1_2b_response",top)]:
                result.append(dict(variant=variant,population=population,n_genes=len(ids),contrast=label,**stats))
            for sample,value in score.items():
                row=manifest.loc[sample]
                group="shared_control" if sample in shared else "Etv_control_only" if sample in a_unique else (
                    "Top_control_only" if sample in b_unique else "Etv1_KD" if sample in at else
                    "Top1_2b_KD" if sample in bt else "other_FANS")
                scores.append(dict(population=population,variant=variant,n_genes=len(ids),accession=sample,
                    nominal_rep=row.rep,condition=row.condition,group=group,ratio_score=value,
                    opposite_fraction=body.loc[sample,"opposite_fraction"],
                    STAR_strand_ratio=quality.loc[sample,"strand_ratio_R2_to_R1"]))
            controls=manifest.loc[manifest.assay.eq("FANS")&manifest.condition.eq("ctrl")].index
            for metric,values in [("opposite_fraction",body.opposite_fraction),("STAR_strand_ratio",quality.strand_ratio_R2_to_R1)]:
                correlations.append(dict(population=population,variant=variant,metric=metric,n_controls=len(controls),
                    pearson=pearsonr(score.loc[controls],values.loc[controls]).statistic,
                    spearman=spearmanr(score.loc[controls],values.loc[controls]).statistic))
    pd.DataFrame(result).to_csv(OUT/"gradient_control_decomposition.tsv",sep="\t",index=False)
    pd.DataFrame(scores).to_csv(OUT/"gradient_control_library_scores.tsv",sep="\t",index=False)
    pd.DataFrame(correlations).to_csv(OUT/"gradient_control_qc_correlations.tsv",sep="\t",index=False)


if __name__=="__main__":
    main()
