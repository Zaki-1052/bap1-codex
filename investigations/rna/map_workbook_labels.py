#!/usr/bin/env python
# research/investigations/rna/map_workbook_labels.py
"""Map mixed original workbook labels (mostly symbols, some Ensembl IDs)."""
import argparse
import csv
from collections import defaultdict
from pathlib import Path

p=argparse.ArgumentParser()
p.add_argument("tables",type=Path)
a=p.parse_args()
annotation=list(csv.DictReader((a.tables/"gencode_vM10_genes_bed_coordinates.tsv").open(),delimiter="\t"))
symbols=defaultdict(list)
stable_ids=defaultdict(list)
for gene in annotation:
    symbols[gene["gene_symbol"]].append(gene)
    stable_ids[gene["gene_id_unversioned"]].append(gene)
labels=set()
counts=[]
for workbook in ("adult","p12_tads","p12_early_modality","young_vs_adult_ctrl"):
    rows=list(csv.DictReader((a.tables/f"{workbook}_genes.tsv").open(),delimiter="\t"))
    values=[r["gene_symbol"] for r in rows]
    id_labels=[label for label in values if label.startswith("ENSMUSG")]
    counts.append(dict(workbook=workbook,n_labels=len(values),n_ensmusg_labels=len(id_labels),
                       n_symbol_labels=len(values)-len(id_labels)))
    labels.update(values)
rows=[]
ann_cols=list(annotation[0].keys())
for label in sorted(labels):
    label_type="ensembl_id" if label.startswith("ENSMUSG") else "symbol"
    matches=stable_ids[label.split(".",1)[0]] if label_type=="ensembl_id" else symbols[label]
    row={"original_workbook_label":label, "label_type":label_type, "vM10_n_matches":len(matches)}
    match=matches[0] if len(matches)==1 else {}
    row.update({f"vM10_{col}":match.get(col,"NA") for col in ann_cols})
    rows.append(row)
for f, data in (("workbook_gene_label_annotation",rows),("workbook_mixed_label_audit",counts)):
    with (a.tables/f"{f}.tsv").open("w") as h:
        w=csv.DictWriter(h,fieldnames=list(data[0]),delimiter="\t")
        w.writeheader()
        w.writerows(data)
