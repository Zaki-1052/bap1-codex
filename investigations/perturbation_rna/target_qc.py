#!/usr/bin/env python
# research/investigations/perturbation_rna/target_qc.py
"""Trace target knockdown and fixed candidate RNA abundance across public libraries."""
from pathlib import Path
import numpy as np
import pandas as pd
from selected import CANDIDATES
from etv1_candidates import CANDIDATES as LITERATURE_CANDIDATES

HERE=Path(__file__).resolve().parent
OUT=HERE/"results"
RNA=HERE.parent/"rna/tables"
CANDIDATES=set(CANDIDATES)|set(LITERATURE_CANDIDATES)|{"Slc8a1","Ubash3b","Rgs6","Bdnf","St8sia5","Tspan9"}


def main():
    annotation=pd.read_table(RNA/"gencode_vM10_genes_bed_coordinates.tsv")
    selected=annotation.loc[annotation.gene_symbol.isin(CANDIDATES),["gene_id","gene_id_unversioned","gene_symbol"]]
    meta=pd.read_table(OUT/"sample_manifest.tsv")
    records=[]
    for measure,path in [("exon",OUT/"star_counts_primary.tsv.gz"),("body",OUT/"body_counts_body.tsv.gz"),
                         ("filtered_intronic",OUT/"body_counts_introns.tsv.gz")]:
        if not path.is_file():
            continue
        mat=pd.read_table(path,index_col="gene_id")
        total=mat.sum(axis=0)
        ids=mat.index.intersection(selected.gene_id)
        values=mat.loc[ids]
        cpm=1e6*values/total
        raw=values.stack().rename("raw_count").rename_axis(["gene_id","run_accession"]).reset_index()
        norm=cpm.stack().rename("CPM").rename_axis(["gene_id","run_accession"]).reset_index()
        joined=raw.merge(norm,on=["gene_id","run_accession"],validate="one_to_one")
        joined=joined.merge(selected,on="gene_id",validate="many_to_one")
        joined=joined.merge(meta[["run_accession","assay","condition","rep"]],on="run_accession",how="left",validate="many_to_one")
        joined["measure"]=measure
        records.append(joined)
    pd.concat(records,ignore_index=True).to_csv(OUT/"public_candidate_library_counts.tsv",sep="\t",index=False)
    results=[]
    for label,dir in [("exon","public_de"),("body","public_de_body"),("filtered_intronic","public_de_introns")]:
        for path in (OUT/dir).glob("*_effects.tsv.gz"):
            frame=pd.read_table(path)
            sub=frame.merge(selected,on="gene_id",validate="many_to_one")
            sub["contrast"]=path.name.removesuffix("_effects.tsv.gz")
            sub["measure"]=label
            results.append(sub)
    if results:
        pd.concat(results,ignore_index=True).to_csv(OUT/"public_candidate_contrasts.tsv",sep="\t",index=False)


if __name__=="__main__":
    main()
