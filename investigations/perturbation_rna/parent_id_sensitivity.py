#!/usr/bin/env python
# research/investigations/perturbation_rna/parent_id_sensitivity.py
"""Sensitivity retaining M11's parent gene when M10 has a shorter same-locus gene."""
from pathlib import Path
import pandas as pd
from verify_crosswalk import gene_sets, run_sets, overlap_fraction

HERE=Path(__file__).resolve().parent
OUT=HERE/"results"
RNA=HERE.parent/"rna/tables"


def main():
    mapped=pd.read_table(OUT/"published_transcript_crosswalk.tsv.gz")
    annotation=pd.read_table(RNA/"gencode_vM10_genes_bed_coordinates.tsv").set_index("gene_id_unversioned")
    candidates=mapped.loc[mapped.verified_reason.eq("incongruent_locus") & mapped.m11_gid.notna()]
    for index,row in candidates.iterrows():
        if row.m11_gid not in annotation.index:
            continue
        parent=annotation.loc[row.m11_gid]
        if not row["name"]==row.m11_name==parent.gene_symbol:
            continue
        reciprocal=overlap_fraction(parent.chrom,parent.start,parent.end,row.m11_chrom,
                                    row.m11_start,row.m11_end)
        if reciprocal>=.8:
            mapped.loc[index,"verified_gid"]=row.m11_gid
            mapped.loc[index,"verified_symbol"]=parent.gene_symbol
            mapped.loc[index,"verified_reason"]="M11_parent_gene_shorter_M10_locus"
            mapped.loc[index,"m10_gene_in_m11_transcript"]=reciprocal
            print(row.panel,row.tx,row.m11_gid,row.m11_name,reciprocal,flush=True)
    mapped.to_csv(OUT/"published_transcript_crosswalk_parent_id.tsv.gz",sep="\t",index=False)
    run_sets(gene_sets(mapped,False),"parent_id")


if __name__=="__main__":
    main()
