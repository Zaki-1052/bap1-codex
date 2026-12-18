#!/usr/bin/env python
# research/investigations/rna/map_workbook_updated_symbols.py
"""Resolve updated mouse gene symbols through public NCBI stable cross-references.

Historical workbook labels use newer symbols than GENCODE vM10 for many
genes. Keep direct version-independent Ensembl identity, exact symbols,
and unique aliases explicit; expose conflicts instead of assigning them.
"""
import argparse
import csv
import gzip
from collections import defaultdict
from pathlib import Path
import pandas as pd

p=argparse.ArgumentParser()
p.add_argument("tables",type=Path)
p.add_argument("geneinfo",type=Path)
a=p.parse_args()
t=a.tables
anno=pd.read_table(t/"gencode_vM10_genes_bed_coordinates.tsv")
assert not anno.gene_id_unversioned.duplicated().any()
stable=anno.set_index("gene_id_unversioned")
stable_ids=set(stable.index)
old_symbols=defaultdict(set)
official=defaultdict(set)
alias=defaultdict(set)
for r in anno.itertuples():old_symbols[r.gene_symbol].add(r.gene_id_unversioned)
with gzip.open(a.geneinfo,"rt") as f:
    for row in csv.DictReader(f,delimiter="\t"):
        ids={x.removeprefix("Ensembl:") for x in row["dbXrefs"].split("|") if x.startswith("Ensembl:")}
        ids=ids.intersection(stable_ids)
        if not ids:continue
        for name in {row["Symbol"],row["Symbol_from_nomenclature_authority"]}-{"-",""}:official[name].update(ids)
        for name in row["Synonyms"].split("|"):
            if name not in ("","-"):alias[name].update(ids)
original=pd.read_table(t/"workbook_gene_label_annotation.tsv")
new=[]
for name in original.original_workbook_label:
    direct={name.split(".")[0]} if name.startswith("ENSMUSG") and name.split(".")[0] in stable_ids else set()
    old=old_symbols[name]
    current=official[name]
    altern=alias[name]
    exact=direct|old|current
    if len(exact)>1:
        selected=set();method="conflicting_exact_mappings"
    elif len(exact)==1:
        selected=exact
        method="direct_stable_id" if direct else ("exact_vM10_symbol" if old else "updated_official_symbol")
    elif len(altern)==1:
        selected=altern;method="unique_NCBI_alias"
    elif len(altern)>1:
        selected=set();method="ambiguous_NCBI_alias"
    else:
        selected=set();method="unmapped"
    r=dict(original_workbook_label=name,mapping_method=method,
           direct_candidates=",".join(sorted(direct)),old_symbol_candidates=",".join(sorted(old)),
           current_official_candidates=",".join(sorted(current)),alias_candidates=",".join(sorted(altern)))
    if selected:
        k=next(iter(selected))
        matched=stable.loc[k]
        for col in anno.columns:
            r["vM10_"+col]=k if col=="gene_id_unversioned" else matched[col]
    else:
        for col in anno.columns:r["vM10_"+col]=None
    new.append(r)
result=pd.DataFrame(new)
result.to_csv(t/"workbook_gene_label_annotation_updated_symbols.tsv",sep="	",index=False,na_rep="NA")
audit=[]
for source in ("adult","p12_tads","p12_early_modality","young_vs_adult_ctrl"):
    df=pd.read_table(t/f"{source}_genes.tsv")
    joined=df[["gene_symbol"]].merge(result,left_on="gene_symbol",right_on="original_workbook_label",validate="1:1")
    for method,n in joined.mapping_method.value_counts().items():
        audit.append(dict(source=source,mapping_method=method,n=int(n)))
    dup=joined.vM10_gene_id.notna() & joined.vM10_gene_id.duplicated(keep=False)
    audit.append(dict(source=source,mapping_method="mapped_duplicate_gene_id_rows",n=int(dup.sum())))
pd.DataFrame(audit).to_csv(t/"workbook_updated_mapping_audit.tsv",sep="	",index=False)
