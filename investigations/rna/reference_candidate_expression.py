#!/usr/bin/env python
# research/investigations/rna/reference_candidate_expression.py
"""Cell-type expression context for candidate genes from external sorted nuclei."""
import argparse
from pathlib import Path
import pandas as pd
import numpy as np

p=argparse.ArgumentParser()
p.add_argument("tables",type=Path)
p.add_argument("reference",type=Path)
a=p.parse_args()
counts=pd.read_table(a.reference/"xu_mouse_gfp_antibody_counts.tsv").set_index("Gene")
# Metadata from Xu et al. 2018, Figure 1 main notebook, declared in column order.
classes=(["Granule"]*3+["Purkinje"]*4+["Bglia"]*4+["Granule"]*3+
         ["Purkinje"]*3+["Basket"]*3+["Astrocyte"]*2+["Oligo_all"]+
         ["Oligo"]*2+["OPC"]*2)
labels=["GFP"]*11+["Ant"]*16
assert len(classes)==len(labels)==len(counts.columns)==27
metadata=pd.DataFrame({"sample":counts.columns,"cell_class":classes,"sorting_method":labels})
metadata.to_csv(a.tables/"xu_reference_sample_metadata.tsv",sep="	",index=False)
# Antibody-sorted reference cell classes except aggregate unsplit Oligo_all.
# Bergmann glia available only through GFP sorting; include in descriptive
# abundance table with its distinct sorting label and no cross-class claim.
cpms=counts.div(counts.sum(axis=0),axis=1)*1e6
targets=pd.read_table(a.tables/"candidate_gene_list.tsv").gene_symbol.tolist()
targets+=["Eomes","Hcrtr2","Gabra6","Grin2c","Mki67"]
if (a.tables/"tet_regulator_candidates.tsv").exists():
    targets+=pd.read_table(a.tables/"tet_regulator_candidates.tsv").gene_symbol.tolist()
targets=list(dict.fromkeys(targets))
rows=[]
for gene in targets:
    if gene not in cpms.index:continue
    for (cell,method),m in metadata.groupby(["cell_class","sorting_method"]):
        v=cpms.loc[gene,m["sample"]].to_numpy(float)
        rows.append(dict(gene_symbol=gene,cell_class=cell,sorting_method=method,n_libraries=len(v),
                         mean_whole_gene_CPM=v.mean(),min_CPM=v.min(),max_CPM=v.max()))
pd.DataFrame(rows).to_csv(a.tables/"xu_reference_candidate_context.tsv",sep="	",index=False)
