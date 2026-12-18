#!/usr/bin/env python
# research/investigations/rna/workbook_sex_correspondence.py
"""Validate library identity using sex-linked RNA and independent depth evidence."""
import argparse
from itertools import permutations
from pathlib import Path
import numpy as np
import pandas as pd

p=argparse.ArgumentParser()
p.add_argument("tables",type=Path)
a=p.parse_args();t=a.tables
y_genes=["Kdm5d","Eif2s3y","Uty","Ddx3y"]
rows=[]
for source in ["adult","adult_te","p12_tads","p12_early_modality"]:
    x=pd.read_table(t/f"{source}_genes.tsv").set_index("gene_symbol")
    if source=="adult_te":columns=[c for c in x if c.startswith("normalized_")]
    else:columns=[c for c in x if ("ctrl" in c or "mut" in c)]
    for sample in columns:
        y=x.loc[y_genes,sample].astype(float)
        median=float(y.median())
        # Strong Y-gene expression yields a clear diagnostic separated by
        # orders of magnitude. The threshold is fixed within this QC.
        sex="male" if median>=50 else "female"
        rows.append({"source":source,"workbook_sample":sample,"median_Y_gene_normalized_count":median,
                     "rna_inferred_sex":sex,**y.to_dict(),"Xist":x.at["Xist",sample] if "Xist" in x.index else np.nan})
sex=pd.DataFrame(rows)
adult_map=pd.read_table(t/"adult_workbook_te_library_matches.tsv")
early_bio=pd.read_table(t/"public_rnaseq_biology.tsv")
public_counts=pd.read_table(t/"public_rnaseq_samples.tsv")[["accession","read_count"]]
early=early_bio[early_bio.stage=="p12"].merge(public_counts,on="accession").sort_values("public_name")
sex["proposed_public_name"]=pd.NA
sex["metadata_sex"]=pd.NA
sex["metadata_age_days"]=np.nan
for i,row in sex.iterrows():
    source=row.source;name=row.workbook_sample
    if source=="adult":
        m=adult_map[adult_map.workbook_sample==name]
    elif source=="adult_te":
        m=early_bio[early_bio.public_name==name.removeprefix("normalized_")]
    else:
        m=pd.DataFrame()
        # Ordered candidate mapping only, and separate for each release.
        group="mut" if "mut" in name else "ctrl"
        candidates=sorted(sex[(sex.source==source)&sex.workbook_sample.str.contains(group)].workbook_sample)
        public=early[early.condition==group]
        m=public.iloc[[candidates.index(name)]]
    if len(m)==1:
        sex.at[i,"proposed_public_name"]=m.public_name.item()
        sex.at[i,"metadata_sex"]=m.sex.item()
        sex.at[i,"metadata_age_days"]=m.age_days.item()
sex["sex_matches_proposed_metadata"]=sex.rna_inferred_sex==sex.metadata_sex
sex.to_csv(t/"workbook_sex_rna_checks.tsv",sep="\t",index=False)
# Add independent sex constraint to the old depth-only assignment scan.
candidates={}
for source in ["p12_tads","p12_early_modality"]:
    x=pd.read_table(t/f"{source}_inferred_integer_counts.tsv").set_index("gene_symbol")
    # Common released genes yield exact equality for the common sample IDs.
    s=sex[sex.source==source].copy()
    for sample,total in x.sum().items():
        old=sample.removeprefix("young_").removesuffix("_P12")
        this=s[s.workbook_sample==sample].rna_inferred_sex.item()
        if old in candidates:
            assert candidates[old][1]==this
            continue
        candidates[old]=(float(total),this)
depth=pd.read_table(t/"p12_sorted_depth_correspondence_clue.tsv")
ref=depth[(depth.release=="p12_tads")&(depth.condition=="ctrl")].inferred_gene_count_per_public_pair.median()
r=[]
for group in ("ctrl","mut"):
    m=early[early.condition==group]
    ids=[k for k in candidates if k.startswith(group+"_")]
    for assignment in permutations(ids,len(m)):
        if any(candidates[old][1]!=public_sex for old,public_sex in zip(assignment,m.sex)):
            continue
        ratios=np.array([candidates[k][0]/n for k,n in zip(assignment,m.read_count)])
        r.append(dict(group=group,old_ids_in_public_order=",".join(assignment),
                      missing_old_ids=",".join(sorted(set(ids)-set(assignment))),
                      rmse_to_ctrl_depth_median=np.sqrt(np.mean((ratios-ref)**2)),
                      min_fraction=ratios.min(),max_fraction=ratios.max()))
pd.DataFrame(r).sort_values(["group","rmse_to_ctrl_depth_median"]).to_csv(
 t/"p12_sex_constrained_depth_assignments.tsv",sep="\t",index=False)
