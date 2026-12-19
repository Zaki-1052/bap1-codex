#!/usr/bin/env python
# research/investigations/perturbation_rna/coverage_intervals.py
"""Build reproducible disjoint exon and intron segments in the shared mm10 annotation."""
from pathlib import Path
import collections
import re
import pandas as pd

HERE=Path(__file__).resolve().parent
OUT=HERE/"results"
RNA=HERE.parent/"rna/tables"
GTF=Path("/data2/rs_256/rnaseq/mouse/gencode.vM10.annotation.gtf")
AUTOSOMES=[f"chr{i}" for i in range(1,20)]


def merge_intervals(intervals):
    out=[]
    for start,end in sorted(set(intervals)):
        if out and start<=out[-1][1]:
            out[-1]=(out[-1][0],max(end,out[-1][1]))
        else:
            out.append((start,end))
    return out


def complements(start,end,intervals):
    result=[]
    prev=start
    for a,b in intervals:
        assert start<=a<b<=end
        if a>prev:
            result.append((prev,a))
        prev=b
    if prev<end:
        result.append((prev,end))
    return result


def overlap_flags(genes):
    flags={}
    for chrom,g in genes.groupby("chrom"):
        active=[]
        for row in g.sort_values(["start","end"]).itertuples(index=False):
            active=[item for item in active if item[0]>row.start]
            flags.setdefault(row.gene_id,False)
            if active:
                flags[row.gene_id]=True
                for _,key in active:
                    flags[key]=True
            active.append((row.end,row.gene_id))
    return flags


def intersect(intervals,start,end):
    return [(max(a,start),min(b,end)) for a,b in intervals if max(a,start)<min(b,end)]


def main():
    genes=pd.read_table(RNA/"gencode_vM10_genes_bed_coordinates.tsv")
    genes=genes.loc[genes.chrom.isin(AUTOSOMES)].copy()
    assert genes.gene_id.is_unique
    metadata=genes.set_index("gene_id")
    exon_rows=collections.defaultdict(list)
    gid_pattern=re.compile(r'gene_id "([^"]+)"')
    with GTF.open() as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            cols=line.rstrip("\n").split("\t")
            if cols[0] not in AUTOSOMES or cols[2]!="exon":
                continue
            gid=gid_pattern.search(cols[8]).group(1)
            if gid not in metadata.index:
                raise KeyError(gid)
            start,end=int(cols[3])-1,int(cols[4])
            exon_rows[gid].append((start,end))
    print("autosomal genes",len(genes),"with exons",len(exon_rows),flush=True)
    genes["overlap_other_gene"]=genes.gene_id.map(overlap_flags(genes))
    records=[]
    for g in genes.itertuples(index=False):
        if g.gene_id not in exon_rows:
            continue
        exons=merge_intervals(exon_rows[g.gene_id])
        introns=complements(g.start,g.end,exons)
        assert sum(b-a for a,b in exons+introns)==g.end-g.start
        features={"exon_union":exons,"intron_only":introns,
                  "full_body":[(g.start,g.end)]}
        if g.end-g.start>=100000:
            # Compare the first and last internal quartile, reducing influence
            # of the precise annotated TSS and alternative terminal exon.
            boundaries=[g.start+int((g.end-g.start)*fraction) for fraction in (0.05,0.25,0.75,0.95)]
            low_q=(boundaries[0],boundaries[1])
            high_q=(boundaries[2],boundaries[3])
            first,last=(low_q,high_q) if g.strand=="+" else (high_q,low_q)
            for label,(a,b) in (("body5p",first),("body3p",last)):
                features[label]=[(a,b)]
                features[label+"_intronic"]=intersect(introns,a,b)
        for feature,segments in features.items():
            records.extend((g.gene_id,g.chrom,a,b,feature) for a,b in segments)
    regions=pd.DataFrame(records,columns=["gene_id","chrom","start","end","feature"])
    regions.to_csv(OUT/"coverage_intervals.tsv.gz",sep="\t",index=False)
    genes.to_csv(OUT/"coverage_gene_annotation.tsv.gz",sep="\t",index=False)
    totals=regions.assign(length=regions.end-regions.start).groupby("feature").length.agg(["count","sum"])
    print(totals.to_string())


if __name__=="__main__":
    main()
