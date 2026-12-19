#!/usr/bin/env python
# research/investigations/perturbation_rna/etv1_candidates.py
"""Inspect independent repeatedly tested ETV1-responsive maturation genes."""
from pathlib import Path
import pandas as pd
from normal_links import input_effects

HERE=Path(__file__).resolve().parent
OUT=HERE/"results"
CANDIDATES={
    "Etv1":"Target transcription factor; activity-induced and ETV1 autoregulation",
    "Grin2c":"Abe direct promoter occupancy and motif perturbation; NFI occupancy ETV1 dependent",
    "Gabra6":"Abe direct promoter occupancy and in vivo shRNA; NFI occupancy ETV1 dependent",
    "Tiam1":"Abe reporter and maturation battery; NFI occupancy ETV1 dependent",
    "Nptx1":"Abe reporter and maturation battery; NFI occupancy ETV1 dependent",
    "Rps6ka1":"NFI occupancy ETV1 dependent in P10 cerebella",
    "Nab2":"Comparator NFI-late gene less affected in P10 Etv1-null expression, no early NFI occupancy",
    "Slc17a7":"Abe maturation battery qPCR panel",
    "Kcna1":"Abe maturation battery qPCR panel",
    "Wnt7a":"Abe maturation battery qPCR panel",
    "Camkk2":"Abe maturation battery qPCR panel",
    "Kcnk3":"Abe maturation battery qPCR panel",
    "Slc12a5":"Abe maturation battery qPCR panel",
    "Gabra1":"Abe maturation battery qPCR panel",
    "Ets2":"Abe ETV1-dependent induction in culture",
    "Arc":"Korb neuronal activity-induced Brd4-responsive gene",
    "Fos":"Korb neuronal activity-induced Brd4-responsive gene",
    "Nr4a1":"Korb neuronal activity-induced Brd4-responsive gene",
    "Brd4":"Target acetyl-lysine reader",
    "Top1":"Target topoisomerase",
    "Top2b":"Target topoisomerase",
    "Rgs6":"Published control guide target"
}


def main():
    effects,normal=input_effects()
    candidate=effects.loc[effects.symbol.isin(CANDIDATES)].copy()
    candidate["evidence"]=candidate.symbol.map(CANDIDATES)
    source=pd.read_table(OUT/"published_gene_sets_verified.tsv")
    panel=source.pivot(index="gid",columns="panel",values="published_effect")
    stage=normal.pivot(index="gid",columns="contrast",values="logFC")
    candidate=candidate.merge(panel,left_on="gid",right_index=True,how="left",validate="many_to_one")
    candidate=candidate.merge(stage,left_on="gid",right_index=True,how="left",validate="many_to_one")
    candidate.to_csv(OUT/"literature_candidate_effects.tsv",sep="\t",index=False)


if __name__=="__main__":
    main()
