#!/usr/bin/env python
# research/investigations/rna/match_partial_early_libraries.py
"""Match completed public early samples without waiting for all libraries.

For each genotype, exhaustively assign available public expression profiles
to distinct historical workbook libraries of the same RNA-inferred sex.
Use high-abundance genes and within-subset centered log-count profiles so
gene abundance itself does not drive matching. This is a fingerprint, not
an expression-effect test. Complete fits will provide an additional check.
"""
import argparse
from itertools import permutations
import json
from pathlib import Path
import numpy as np
import pandas as pd

p=argparse.ArgumentParser()
p.add_argument("tables",type=Path)
p.add_argument("quant",type=Path)
a=p.parse_args()
t=a.tables
bio=pd.read_table(t/"public_rnaseq_biology.tsv")
manifest=pd.read_table(t/"public_rnaseq_samples.tsv")
bio=bio[bio.stage=="p12"].merge(manifest[["accession","read_count"]],on="accession")
sex=pd.read_table(t/"workbook_sex_rna_checks.tsv")
annotation=pd.read_table(t/"gencode_vM10_genes_bed_coordinates.tsv")
annotation=annotation[~annotation.gene_symbol.duplicated(keep=False)].set_index("gene_id")
tx2gene=pd.read_table(t/"gencode_vM10_transcript_gene.tsv").set_index("transcript_id")
x=pd.read_table(t/"p12_tads_inferred_integer_counts.tsv").set_index("gene_symbol")
y=pd.read_table(t/"p12_early_modality_inferred_integer_counts.tsv").set_index("gene_symbol")
common=x.index.intersection(y.index)
x=x.loc[common]
y=y.loc[common]
x.columns=[s.removeprefix("young_") for s in x.columns]
y.columns=[s.removesuffix("_P12") for s in y.columns]
for library in x.columns.intersection(y.columns):
    assert np.array_equal(x[library].values,y[library].values)
x["mut_6"]=y["mut_6"]
sexes={row.workbook_sample.removeprefix("young_").removesuffix("_P12"):row.rna_inferred_sex
       for row in sex[sex.source.isin(["p12_tads","p12_early_modality"])].itertuples()}
q={}
for row in bio.itertuples():
    result=a.quant/row.accession
    f=result/"quant.sf";m=result/"aux_info/meta_info.json"
    if not f.exists() or not m.exists():continue
    meta=json.load(m.open())
    assert meta["num_processed"]==row.read_count
    data=pd.read_table(f).set_index("Name")
    assert data.index.isin(tx2gene.index).all()
    data["gene_id"]=tx2gene.gene_id.reindex(data.index)
    grouped=data.groupby("gene_id").NumReads.sum()
    grouped.index=annotation.gene_symbol.reindex(grouped.index)
    grouped=grouped[grouped.index.notna()]
    assert not grouped.index.duplicated().any()
    q[row.accession]=grouped
if not q:raise RuntimeError("No completed quantification")
q=pd.DataFrame(q)
bio=bio[bio.accession.isin(q.columns)].sort_values("public_name")
genes=x.index.intersection(q.index)
x=x.loc[genes]
q=q.loc[genes]
rows=[]
for group in ("ctrl","mut"):
    m=bio[bio.condition==group]
    if len(m)<2:continue
    libs=[j for j in x.columns if j.startswith(group)]
    new=q.loc[:,m.accession]
    old=x.loc[:,libs]
    # A mean abundance floor restricts the fingerprint to comparatively
    # reliable observations without using the sample match.
    include=(old.mean(axis=1)>100)&(new.mean(axis=1)>100)&(old.min(axis=1)>0)&(new.min(axis=1)>0)
    old=np.log2(old.loc[include]+1)
    new=np.log2(new.loc[include]+1)
    nr=new.sub(new.mean(axis=1),axis=0).to_numpy()
    for match in permutations(libs,len(m)):
        if any(sexes[oldid]!=s for oldid,s in zip(match,m.sex)):continue
        assigned=old.loc[:,list(match)]
        ar=assigned.sub(assigned.mean(axis=1),axis=0).to_numpy()
        cors=[np.corrcoef(ar[:,i],nr[:,i])[0,1] for i in range(len(match))]
        pairs=[]
        for i in range(len(match)):
            for j in range(i):
                pairs.append(np.corrcoef(ar[:,i]-ar[:,j],nr[:,i]-nr[:,j])[0,1])
        rows.append(dict(group=group,n_genes=int(include.sum()),n_completed=len(m),
                 public_names=",".join(m.public_name),public_accessions=",".join(m.accession),
                 historical_assignment=",".join(match),mean_residual_correlation=np.mean(cors),
                 min_sample_residual_correlation=min(cors),mean_pair_contrast_correlation=np.mean(pairs),
                 individual_residual_correlations=",".join(f"{r:.5f}" for r in cors)))
if rows:
    ranked=pd.DataFrame(rows).sort_values(["group","mean_pair_contrast_correlation"],ascending=[True,False])
    # Snapshot name contains library count, never a timestamp. Preserve all
    # assignments investigated as data accumulate.
    n=len(q.columns)
    ranked.to_csv(t/f"p12_partial_fingerprint_{n}_libraries.tsv",sep="\t",index=False)
    print(ranked.groupby("group").head(4).to_string(index=False))
