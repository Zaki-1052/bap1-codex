#!/usr/bin/env python
# research/investigations/perturbation_rna/control_panel_identification.py
"""Identify FANS pooled-control mixtures using unselected genome-wide coverage."""
from pathlib import Path
import itertools
import numpy as np
import pandas as pd
from coverage_contrasts import load_tracks

HERE=Path(__file__).resolve().parent
OUT=HERE/"results"
AUTOSOMES=[f"chr{i}" for i in range(1,20)]


def compare(y,x):
    """Candidate-wise Pearson correlation and median-centered absolute discrepancy."""
    centered=x-x.mean(axis=0)
    target=y-y.mean()
    r=(target@centered)/(np.linalg.norm(target)*np.sqrt((centered**2).sum(axis=0)))
    error=np.abs(x-np.median(x,axis=0)[None,:]-(y-np.median(y))[:,None])
    return r,np.median(error,axis=0)


def main():
    source=pd.read_table(OUT/"sample_manifest.tsv").query('assay=="FANS"')
    controls=source.loc[source.condition.eq("ctrl")].sort_values("rep")
    names=controls.run_accession.tolist()
    assert controls.rep.tolist()==list(range(1,13))
    first=controls.loc[controls.rep.le(6),"run_accession"].tolist()
    top=source.loc[source.condition.eq("top1_2b")].sort_values("rep").run_accession.tolist()
    assert len(top)==6
    tracks=load_tracks()
    annotation=pd.read_table(OUT/"coverage_gene_annotation.tsv.gz").set_index("gene_id")
    selected=set(pd.read_table(OUT/"published_gene_sets_verified.tsv").gid)
    candidates=[indices for size in (2,4,6) for indices in itertools.combinations(range(len(names)),size)]
    weight=np.zeros((len(names),len(candidates)))
    for j,indices in enumerate(candidates):
        weight[list(indices),j]=1/len(indices)
    labels=pd.DataFrame(dict(size=[len(x) for x in candidates],
        controls=[";".join(names[i] for i in x) for x in candidates],
        reps=[";".join(str(int(controls.iloc[i].rep)) for i in x) for x in candidates]))
    rows=[]
    for measure,feature,path in [("body","full_body","body_counts_body.tsv.gz"),
                                 ("exon","exon_union","star_counts_primary.tsv.gz")]:
        raw=pd.read_table(OUT/path,index_col="gene_id")
        ids=annotation.index.intersection(raw.index)
        a=annotation.loc[ids]
        c1=tracks["ctrl_1"].loc[ids,feature]
        c2=tracks["ctrl_2"].loc[ids,feature]
        t=tracks["top1_2b"].loc[ids,feature]
        all_samples=names+top
        counts=raw[all_samples]
        normal=1e6*counts/counts.sum(axis=0)
        eligible=a.chrom.isin(AUTOSOMES)&a.biotype.eq("protein_coding")&c1.ge(1)&c2.ge(1)&t.ge(1)
        eligible &= normal.loc[ids,names].gt(.1).all(axis=1)&normal.loc[ids,top].mean(axis=1).gt(.1)
        masks={"all":eligible,"nonoverlap":eligible&~a.overlap_other_gene,
               "outside_selected":eligible&~a.gene_id_unversioned.isin(selected),
               "nonoverlap_odd_chromosomes":eligible&~a.overlap_other_gene&a.chrom.isin(AUTOSOMES[::2]),
               "nonoverlap_even_chromosomes":eligible&~a.overlap_other_gene&a.chrom.isin(AUTOSOMES[1::2])}
        for population,mask in masks.items():
            used=ids[mask.to_numpy()]
            pub_control=np.log2(c2.loc[used]/c1.loc[used]).to_numpy()
            pub_perturb=np.log2(t.loc[used]/c2.loc[used]).to_numpy()
            assert len(used)>1000
            for normalization in ("mean_library_CPM","pooled_counts"):
                matrix=normal.loc[used] if normalization=="mean_library_CPM" else counts.loc[used]
                candidate=matrix[names].to_numpy()@weight
                reference=matrix[first].mean(axis=1).to_numpy()
                perturb=matrix[top].mean(axis=1).to_numpy()
                # For pooled counts, the library-size factor is an additive
                # constant in every candidate LFC and cancels from both metrics.
                if not (candidate>0).all():
                    raise RuntimeError("A candidate mixture has zero counts despite the expression filter")
                y_control=np.log2(candidate/reference[:,None])
                y_perturb=np.log2(perturb[:,None]/candidate)
                r_c,e_c=compare(pub_control,y_control)
                r_p,e_p=compare(pub_perturb,y_perturb)
                data=labels.assign(measure=measure,population=population,normalization=normalization,n_genes=len(used),
                    control_ratio_r=r_c,control_ratio_mad=e_c,perturbation_ratio_r=r_p,perturbation_ratio_mad=e_p)
                rows.append(data)
    result=pd.concat(rows,ignore_index=True)
    result.to_csv(OUT/"control_panel_candidates.tsv.gz",sep="\t",index=False)
    keys=["measure","population","normalization","size"]
    ranks=[]
    for key,group in result.groupby(keys,sort=False):
        for field,ascending in [("control_ratio_r",False),("perturbation_ratio_r",False),
                                ("control_ratio_mad",True),("perturbation_ratio_mad",True)]:
            subset=group.sort_values(field,ascending=ascending).head(10).copy()
            subset["objective"]=field
            subset["rank"]=range(1,len(subset)+1)
            ranks.append(subset)
    pd.concat(ranks,ignore_index=True).to_csv(OUT/"control_panel_ranks.tsv",sep="\t",index=False)


if __name__=="__main__":
    main()
