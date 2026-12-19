#!/usr/bin/env python
# research/investigations/perturbation_rna/body_annotation.py
"""Construct featureCounts SAF for whole bodies, introns, and intronic quartiles."""
from pathlib import Path
import pandas as pd

HERE=Path(__file__).resolve().parent
OUT=HERE/"results"
RNA=HERE.parent/"rna/tables"


def write_saf(frame,path):
    frame=frame.rename(columns={"gene_id":"GeneID","chrom":"Chr","start":"Start","end":"End","strand":"Strand"})
    frame["Start"]=frame.Start+1
    assert (frame.Start<=frame.End).all()
    assert frame.Strand.isin(["+","-"]).all()
    frame[["GeneID","Chr","Start","End","Strand"]].to_csv(path,sep="\t",index=False)
    print(path.name,len(frame),frame.GeneID.nunique(),flush=True)


def main():
    out=OUT/"body_annotation"
    out.mkdir(exist_ok=True)
    annotation=pd.read_table(RNA/"gencode_vM10_genes_bed_coordinates.tsv")
    assert annotation.gene_id.is_unique
    write_saf(annotation[["gene_id","chrom","start","end","strand"]],out/"gene_body.saf")
    regions=pd.read_table(OUT/"coverage_intervals.tsv.gz")
    regions=regions.merge(annotation[["gene_id","strand"]],on="gene_id",validate="many_to_one")
    intron=regions.loc[regions.feature.eq("intron_only")].copy()
    write_saf(intron,out/"intron_only.saf")
    quartile=regions.loc[regions.feature.isin(["body5p_intronic","body3p_intronic"])].copy()
    quartile["gene_id"]=quartile.gene_id+"|"+quartile.feature
    write_saf(quartile,out/"intronic_quartile.saf")
    exons=regions.loc[regions.feature.eq("exon_union")].copy()
    write_saf(exons,out/"exon_union.saf")


if __name__=="__main__":
    main()
