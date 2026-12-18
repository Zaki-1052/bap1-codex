#!/usr/bin/env python
# research/investigations/rna/adult_candidate_robustness.py
"""Animal-level candidate paired metadata strata and influence sensitivity.

Public Ctrl/Mut suffixes match age/sex/birth/collection. Pairing is a
metadata match, not an established litter pair. P50 and P82 each have
two possible within-stratum matches, so all four assignments are evaluated.
"""
import argparse
from itertools import permutations, product
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import binomtest, t

p=argparse.ArgumentParser()
p.add_argument("tables",type=Path)
a=p.parse_args()
tpath=a.tables
x=pd.read_table(tpath/"adult_te_genes.tsv")
x=x[~x.gene_symbol.duplicated(keep=False)].set_index("gene_symbol")
meta=pd.read_table(tpath/"public_rnaseq_biology.tsv")
meta=meta[meta.stage=="adult"].copy()
strata=["age_days","sex","birth_date","collection_date"]
pairs=[]
for _,group in meta.groupby(strata):
    ctrl=sorted(group[group.condition=="ctrl"].public_name)
    mut=sorted(group[group.condition=="mut"].public_name)
    assert len(ctrl)==len(mut)>0
    pairs.append([(ctrl,list(p)) for p in permutations(mut)])
assignments=[]
for combo in product(*pairs):
    ctrls=[];muts=[]
    for c,m in combo:ctrls.extend(c);muts.extend(m)
    assignments.append((ctrls,muts))
assert len(assignments)==4
targets=["Tet1","Tet2","Tet3","Dnmt1","Dnmt3a","Dnmt3b","Bap1","Mecp2",
         "Slc23a1","Slc23a2","Slc2a1","Slc2a3","Tdg","Eomes","Hcrtr2","Grin2c","Mki67"]
summary=[]
animal_rows=[]
for gene in targets:
    Ctrl=[f"normalized_RNAseqLateCtrl{i}" for i in range(1,8)]
    Mut=[f"normalized_RNAseqLateMut{i}" for i in range(1,8)]
    if gene not in x.index or x.loc[gene,Ctrl+Mut].isna().any():
        continue
    for i,(ctrl,mut) in enumerate(assignments):
        c=x.loc[gene,["normalized_"+col for col in ctrl]].to_numpy(float)
        m=x.loc[gene,["normalized_"+col for col in mut]].to_numpy(float)
        differences=np.log2(m+1)-np.log2(c+1)
        mean=differences.mean()
        se=differences.std(ddof=1)/np.sqrt(len(differences))
        half=t.ppf(.975,len(differences)-1)*se
        loo=[np.delete(differences,k).mean() for k in range(len(differences))]
        positive=int((differences>0).sum());negative=int((differences<0).sum())
        summary.append(dict(gene_symbol=gene,assignment=i,mean_log2_pair_difference=mean,
                            ci95_low=mean-half,ci95_high=mean+half,
                            positive_pairs=positive,negative_pairs=negative,zero_pairs=len(differences)-positive-negative,
                            sign_test_p=binomtest(positive,positive+negative).pvalue if positive+negative else 1,
                            loo_min=min(loo),loo_max=max(loo)))
        for ctrl_id,mut_id,cc,mm,diff in zip(ctrl,mut,c,m,differences):
            age=meta[meta.public_name==ctrl_id].age_days.item()
            animal_rows.append(dict(gene_symbol=gene,assignment=i,control_sample=ctrl_id,
                                    mutant_sample=mut_id,age_days=age,
                                    ctrl_normalized_count=cc,mut_normalized_count=mm,
                                    log2_difference=diff))
pd.DataFrame(summary).to_csv(tpath/"adult_candidate_pair_sensitivity.tsv",sep="\t",index=False)
pd.DataFrame(animal_rows).to_csv(tpath/"adult_candidate_pair_sample_counts.tsv",sep="\t",index=False)
