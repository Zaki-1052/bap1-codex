#!/usr/bin/env python
# research/investigations/perturbation_rna/normal_scores.py
"""Individual Bap1 library scores for fixed independent normal maturation groups."""
from pathlib import Path
import numpy as np
import pandas as pd
from sample_scores import library_inputs, evaluate, AUTOSOMES
from normal_links import input_effects, extra_bap1

HERE=Path(__file__).resolve().parent
OUT=HERE/"results"
RNA=HERE.parent/"rna/tables"


def adult_salmon_libraries():
    meta=pd.read_table(RNA/"public_rnaseq_biology.tsv").query("stage == 'adult'").copy()
    meta["sample"]=meta.accession
    meta["pair"]=meta.public_name.str.extract(r"(\d+)$").astype(int)
    for _,group in meta.groupby("pair"):
        assert len(group)==2
        for column in ("age_days","sex","collection_date","birth_date"):
            assert group[column].nunique()==1
    counts=pd.read_table(RNA/"salmon_adult_adjusted_normalized_counts.tsv")
    counts["gid"]=counts.gene_id.str.split(".").str[0]
    counts=counts.set_index("gid").drop(columns="gene_id")
    assert set(counts.columns)==set(meta["sample"]) and counts.notna().all().all()
    return counts,meta


def balanced_scores(eligible, up, down, logcounts, match):
    if match=="unmatched":
        return logcounts.loc[up].mean(axis=0)-logcounts.loc[down].mean(axis=0),len(up),len(down),len(up),len(down)
    data=eligible.copy()
    data["length_decile"]=pd.qcut(np.log10(data.length),10,labels=False)
    data["baseline_decile"]=pd.qcut(np.log2(data.baseline),10,labels=False)
    strata=["length_decile"] if match=="length" else ["length_decile","baseline_decile"]
    score_sum=None
    total=0
    n_up=n_dn=0
    for _,g in data.groupby(strata):
        a=g.index.intersection(up)
        b=g.index.intersection(down)
        weight=min(len(a),len(b))
        if weight==0:
            continue
        value=logcounts.loc[a].mean(axis=0)-logcounts.loc[b].mean(axis=0)
        score_sum=value*weight if score_sum is None else score_sum+value*weight
        n_up+=len(a)
        n_dn+=len(b)
        total+=weight
    if total==0:
        raise ValueError("No population overlap after matching")
    return score_sum/total,n_up,n_dn,total,total


def main():
    effects,normal=input_effects()
    zhao=pd.read_table(OUT/"zhao_published_normal_genes.tsv")
    zhao_sets={"zhao_selected_d8_minus_d4":
                  (set(zhao.loc[zhao.direction.eq("gain"),"gid"]),
                   set(zhao.loc[zhao.direction.eq("loss"),"gid"]))}
    sepp_sets={}
    for contrast,g in normal.groupby("contrast"):
        # All normally measured genes passing a directional effect threshold.
        # No Bap1 response enters the reference set definition.
        for threshold in (.585,1.0):
            qualified=g.loc[g.low_cpm.ge(1)&g.high_cpm.ge(1)]
            key=f"{contrast}_abs{threshold}"
            sepp_sets[key]=(set(qualified.loc[qualified.logFC.ge(threshold),"gid"]),
                            set(qualified.loc[qualified.logFC.le(-threshold),"gid"]))
    records=[]
    libs=[]
    for stage, b in effects.groupby("stage"):
        counts,meta=adult_salmon_libraries() if stage=="adult_salmon" else library_inputs(stage)
        eligible=b.loc[b.chrom.isin(AUTOSOMES)&b.bap1.notna()&b.baseline.ge(10)].set_index("gid")
        eligible=eligible.loc[eligible.index.intersection(counts.index)]
        logcounts=np.log2(counts.loc[eligible.index]+1)
        for contrast,(up,down) in {**zhao_sets,**sepp_sets}.items():
            up=eligible.index.intersection(up)
            down=eligible.index.intersection(down)
            overlap = up.intersection(down)
            up=up.difference(overlap)
            down=down.difference(overlap)
            for matching in ("unmatched","length","length_baseline"):
                if len(up)<3 or len(down)<3:
                    continue
                score,n_up,n_dn,w_up,w_dn=balanced_scores(eligible,up,down,logcounts,matching)
                records.append(dict(stage=stage,contrast=contrast,matching=matching,
                    initial_up=len(up),initial_down=len(down),used_up=n_up,used_down=n_dn,
                    weight_up=w_up,weight_down=w_dn,**evaluate(score,meta)))
                for sample,value in score.items():
                    libs.append(dict(stage=stage,contrast=contrast,matching=matching,sample=sample,score=value))
    pd.DataFrame(records).to_csv(OUT/"normal_library_models.tsv",sep="\t",index=False)
    pd.DataFrame(libs).to_csv(OUT/"normal_library_scores.tsv",sep="\t",index=False)


if __name__=="__main__":
    main()
