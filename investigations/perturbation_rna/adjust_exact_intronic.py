#!/usr/bin/env python
# research/investigations/perturbation_rna/adjust_exact_intronic.py
"""Cross-study exact intronic total and distal/proximal response after context adjustment."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import pearsonr
import statsmodels.api as sm
from full_effects import residualized
from normal_links import FEATURES
from normal_scores import adult_salmon_libraries
from aggregate_summary import block_resample

HERE=Path(__file__).resolve().parent
OUT=HERE/"results"
LAB=HERE.parent/"long_genes/results"
RNA=HERE.parent/"rna/tables"
PANEL="etv1_provisional"
RNG=np.random.default_rng(98763)


def matrices(count, gene, decile, names, sizes):
    # The full gene and each endpoint have their own count sum before pseudocount.
    groups={"total":np.ones(len(decile),dtype=bool),"first":decile.isin([0,1,2]),"last":decile.isin([7,8,9])}
    result={}
    for name,select in groups.items():
        selected=count.loc[select,names].groupby(gene.loc[select]).sum()
        result[name]=np.log2((selected+.5)/sizes[names])
    common=result["first"].index.intersection(result["last"].index)
    result["ratio"]=result["last"].loc[common]-result["first"].loc[common]
    return result


def load():
    genes=pd.read_table(OUT/"raw_fans_bap1_gradient_common.tsv.gz")
    ref=pd.read_table(OUT/"sepp_gene_reference.tsv.gz")
    normal=[name+"_logFC" for name in FEATURES]
    specificity=["P7_all_GC_specificity","P14_all_GC_specificity","adult_GC_defined_specificity"]
    abundance=["P7_all_GC_mean_gc_cpm","P14_all_GC_mean_gc_cpm","adult_GC_defined_mean_gc_cpm"]
    lab_meta=pd.read_table(RNA/"public_rnaseq_biology.tsv").query('stage=="adult"').copy()
    lab_meta["rep"]=lab_meta.public_name.str.extract(r"(\d+)$").astype(int)
    samples=lab_meta.public_name.tolist()
    lab_size=pd.read_table(RNA/"adult_te_size_factors.tsv").set_index("sample").size_factor
    assert set(samples)==set(lab_size.index)
    lab=pd.read_table(LAB/"intron_pairs_sense.tsv.gz")
    lab_matrices=matrices(lab,lab.gid,lab.decile,samples,lab_size)
    external_meta=pd.read_table(OUT/"public_contrast_membership_provisional.tsv").query('contrast==@PANEL').copy()
    samples=external_meta.run_accession.tolist()
    external_size=pd.read_table(OUT/"public_de_body"/f"{PANEL}_normalization.tsv").set_index("run_accession")
    external_size=external_size.filtered_assigned_fragments*external_size.norm_factor
    external_size/=np.exp(np.log(external_size).mean())
    external=pd.read_table(OUT/"reference_intronic_deciles_sense.tsv.gz",index_col="GeneID")
    ann=pd.read_table(OUT/"reference_intronic_decile_annotation.tsv.gz",index_col="GeneID").loc[external.index]
    external_matrices=matrices(external,ann.gid,ann.decile,samples,external_size)
    exon=pd.read_table(OUT/"public_de"/f"{PANEL}_effects.tsv.gz")
    exon["gid"]=exon.gene_id.str.split(".").str[0]
    genes=genes.merge(exon[["gid","logFC","control_CPM"]].rename(columns={"logFC":"etv_exon","control_CPM":"etv_exon_start"}),
                      on="gid",validate="one_to_one")
    genes=genes.merge(ref[["gid",*normal,*specificity,*abundance]],on="gid",validate="one_to_one")
    genes=genes.dropna(subset=normal+specificity+abundance+["log2FoldChange","etv_exon"]).reset_index(drop=True)
    genes[["log_"+a for a in abundance]]=np.log2(genes[abundance]+1)
    normal.extend(["log_"+a for a in abundance])
    assert genes.gid.is_unique
    # Independently reconstruct every original ratio and total effect on the joined genes.
    for name,metadata,source,group,condition_control,field in [("Bap1",lab_meta,"public_name",lab_matrices,"ctrl","intronic_"),
            ("Etv1",external_meta,"run_accession",external_matrices,"control",PANEL+"_intronic_")]:
        control=metadata.loc[metadata.condition.eq(condition_control),source]
        perturbed=metadata.loc[~metadata.condition.eq(condition_control),source]
        for metric in ("first","last","total","ratio"):
            values=group[metric].loc[genes.gid]
            calculated=values[perturbed].mean(axis=1)-values[control].mean(axis=1)
            np.testing.assert_allclose(calculated.to_numpy(),genes[field+metric],atol=1e-7)
    return genes,normal,specificity,lab_matrices,external_matrices,lab_meta,external_meta


def outcome(values,model,design):
    residual=values if design is None else residualized(values,list(values.columns[:-1]),design)
    data=residual[["bap1_total","etv1_total","bap1_ratio","etv1_ratio","block"]]
    pairs={"total":("bap1_total","etv1_total"),"ratio":("bap1_ratio","etv1_ratio")}
    rows=[]
    for label,(a,b) in pairs.items():
        r=pearsonr(data[a],data[b]).statistic
        low,high=block_resample(data,[a,b],lambda x:np.corrcoef(x.T)[0,1])
        rows.append(dict(model=model,measure=label,n=len(data),pearson=r,lo=low,hi=high))
    # Compare response-type correlations directly on the same genes and chromosome blocks.
    difference=pearsonr(data.bap1_total,data.etv1_total).statistic-pearsonr(data.bap1_ratio,data.etv1_ratio).statistic
    lo,hi=block_resample(data,list(data.columns[:-1]),lambda x:np.corrcoef(x.T)[0,1]-np.corrcoef(x.T)[2,3])
    rows.append(dict(model=model,measure="total_minus_ratio",n=len(data),pearson=difference,lo=lo,hi=hi))
    return rows


def main():
    frame,normal,specificity,lab,external,lab_meta,external_meta=load()
    selected=set(pd.read_table(OUT/"published_gene_sets_verified.tsv").gid)
    primary=[]
    split=[]
    assignments=[]
    all_lab_exon,_=adult_salmon_libraries()
    lab_accession=lab_meta.set_index("accession").public_name
    assert set(all_lab_exon.columns)==set(lab_accession.index)
    all_lab_exon=np.log2(all_lab_exon.rename(columns=lab_accession)+1)
    all_external_exon=pd.read_table(OUT/"public_de"/f"{PANEL}_logCPM.tsv.gz")
    all_external_exon["gid"]=all_external_exon.gene_id.str.split(".").str[0]
    all_external_exon=all_external_exon.set_index("gid").drop(columns="gene_id")
    for population,keep in (("all",np.ones(len(frame),dtype=bool)),("outside_selected",~frame.gid.isin(selected))):
        f=frame.loc[keep].reset_index(drop=True)
        gids=f.gid.tolist()
        base=pd.DataFrame({"log_length":np.log2(f.length),"log_bp_first":np.log2(f.bp_first),"log_bp_last":np.log2(f.bp_last)})
        base=sm.add_constant(pd.concat([base,f[normal+specificity]],axis=1))
        values=f[["intronic_total",PANEL+"_intronic_total","intronic_ratio",PANEL+"_intronic_ratio","block"]].copy()
        values.columns=["bap1_total","etv1_total","bap1_ratio","etv1_ratio","block"]
        full_RNA=pd.concat([base,f[["log2FoldChange","etv_exon"]]],axis=1)
        for model,design in (("unadjusted",None),("normal_specificity",base),("plus_both_exon_responses",full_RNA)):
            primary.extend(dict(population=population,**r) for r in outcome(values,model,design))
        for iteration in range(24):
            designs=[]
            responses=[]
            for name,meta,source,group,ctrl,exons in [("bap1",lab_meta,"public_name",lab,"ctrl",all_lab_exon),
                    ("etv1",external_meta,"run_accession",external,"control",all_external_exon)]:
                rep=sorted(meta.rep.unique())
                assert len(rep)==len(meta)//2
                train=RNG.choice(rep,len(rep)//2,replace=False)
                is_train=meta.rep.isin(train)
                is_control=meta.condition.eq(ctrl)
                control_train=meta.loc[is_train&is_control,source]
                control=meta.loc[~is_train&is_control,source]
                perturb=meta.loc[~is_train&~is_control,source]
                assert len(control)==len(perturb)
                estimates={}
                starting={}
                for metric in ("total","ratio"):
                    matrix=group[metric].loc[gids]
                    estimates[name+"_"+metric]=(matrix[perturb].mean(axis=1)-matrix[control].mean(axis=1)).to_numpy()
                    starting[name+"_"+metric+"_baseline"]=matrix[control_train].mean(axis=1).to_numpy()
                exon=exons.loc[gids]
                estimates[name+"_exon"]=(exon[perturb].mean(axis=1)-exon[control].mean(axis=1)).to_numpy()
                starting[name+"_exon_baseline"]=exon[control_train].mean(axis=1).to_numpy()
                responses.append(pd.DataFrame(estimates,index=f.index))
                designs.append(pd.DataFrame(starting,index=f.index))
                for sample,training,gen in zip(meta[source],is_train,is_control):
                    role=("baseline" if gen else "omit") if training else ("control" if gen else "perturbed")
                    assignments.append(dict(population=population,iteration=iteration,study=name,sample=sample,role=role))
            x=pd.concat([*responses,f[["block"]]],axis=1)
            baseline=pd.concat([base,*designs],axis=1)
            with_RNA=pd.concat([baseline,x[["bap1_exon","etv1_exon"]]],axis=1)
            for model,design in (("normal_specificity",base),("independent_baselines",baseline),("plus_heldout_exon_responses",with_RNA)):
                names=["bap1_total","etv1_total","bap1_ratio","etv1_ratio"]
                residual=residualized(x,names,design)
                total=pearsonr(residual.bap1_total,residual.etv1_total).statistic
                ratio=pearsonr(residual.bap1_ratio,residual.etv1_ratio).statistic
                for metric,value in (("total",total),("ratio",ratio),("total_minus_ratio",total-ratio)):
                    split.append(dict(population=population,iteration=iteration,model=model,measure=metric,n=len(f),pearson=value))
    pd.DataFrame(primary).to_csv(OUT/"provisional_exact_intronic_adjusted.tsv",sep="\t",index=False)
    details=pd.DataFrame(split)
    details.to_csv(OUT/"provisional_exact_intronic_rotations.tsv",sep="\t",index=False)
    details.groupby(["population","model","measure","n"],as_index=False).pearson.agg(median="median",smallest="min",largest="max").to_csv(
        OUT/"provisional_exact_intronic_split_summary.tsv",sep="\t",index=False)
    pd.DataFrame(assignments).to_csv(OUT/"provisional_exact_intronic_split_samples.tsv.gz",sep="\t",index=False)


if __name__=="__main__":
    main()
