#!/usr/bin/env python
# research/investigations/rna/compare_early_library_depth.py
"""Compare public RNA read depths to released count totals as weak identity evidence.

This is not the primary identity method: gene assignment rates vary. It
provides an independent clue about which early workbook version was deposited.
"""
import argparse
import csv
from itertools import permutations
from pathlib import Path
import numpy as np
import pandas as pd

p=argparse.ArgumentParser()
p.add_argument("tables",type=Path)
a=p.parse_args()
t=a.tables
meta=pd.read_table(t/"public_rnaseq_biology.tsv")
runs=pd.read_table(t/"public_rnaseq_samples.tsv")
meta=meta.merge(runs[["accession","read_count"]],on="accession",validate="1:1")
early=meta[meta.stage=="p12"].sort_values("public_name")
rows=[]
totals_by_release={}
for label in ("p12_tads","p12_early_modality"):
    x=pd.read_table(t/f"{label}_inferred_integer_counts.tsv")
    totals=x.drop(columns="gene_symbol").sum()
    totals.index=[i.removeprefix("young_").removesuffix("_P12") for i in totals.index]
    totals_by_release[label]=totals
    for group in ("ctrl","mut"):
        sub=early[early.condition==group]
        # Compare same-group sorted suffix orders, with no asserted identity.
        labels=sorted(i for i in totals.index if i.startswith(group+"_"))
        for (_,row),label_old in zip(sub.iterrows(),labels):
            rows.append(dict(release=label,condition=group,old_candidate=label_old,
                             public_candidate=row.public_name,accession=row.accession,
                             workbook_visible_count_total=totals[label_old],
                             public_read_pairs=row.read_count,
                             inferred_gene_count_per_public_pair=totals[label_old]/row.read_count))
pd.DataFrame(rows).to_csv(t/"p12_sorted_depth_correspondence_clue.tsv",sep="\t",index=False)
# Exhaust all candidate mutant assignments, allowing either extra library to
# be excluded. Compare count/pair ratios to the median across candidate
# controls under their sorted order. This is a depth-only matching heuristic.
a_tot=totals_by_release["p12_tads"]
b_tot=totals_by_release["p12_early_modality"]
all_mut={i:a_tot[i] for i in a_tot.index if i.startswith("mut_")}
all_mut["mut_6"]=b_tot["mut_6"]
controls=[r for r in rows if r["release"]=="p12_tads" and r["condition"]=="ctrl"]
ref=np.median([r["inferred_gene_count_per_public_pair"] for r in controls])
mut=early[early.condition=="mut"].copy()
ranked=[]
for assignment in permutations(all_mut,5):
    fraction=np.array([all_mut[id_old]/paired for id_old,paired in zip(assignment,mut.read_count)])
    ranked.append(dict(assignment_old_ids_in_public_order=",".join(assignment),
                       missing_old_id=list(set(all_mut)-set(assignment))[0],
                       rmse_to_control_median=float(np.sqrt(np.mean((fraction-ref)**2))),
                       min_fraction=float(fraction.min()),max_fraction=float(fraction.max())))
pd.DataFrame(ranked).sort_values("rmse_to_control_median").to_csv(
 t/"p12_mutant_depth_assignment_heuristic.tsv",sep="\t",index=False)
print("Median inferred workbook count per public control pair under sorted order",ref)
