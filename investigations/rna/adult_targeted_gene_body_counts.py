#!/usr/bin/env python
# research/investigations/rna/adult_targeted_gene_body_counts.py
"""Targeted adult unique-strand RNA fragment counts in gene bodies and annotated exons.

This genomic overlap sensitivity uses the local STAR BAMs and original
GENCODE vM10, not a replacement genome-wide DESeq2 count workflow.
"""
import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path
import pysam

p=argparse.ArgumentParser()
p.add_argument("rna_data",type=Path)
p.add_argument("tables",type=Path)
a=p.parse_args()
targets=["Tet1","Tet2","Tet3","Dnmt1","Dnmt3a","Dnmt3b","Bap1","Mecp2","Slc23a1","Slc23a2",
         "Slc2a1","Slc2a3","Gclm","Egr1","Cxxc4","Eomes","Hcrtr2"]
genes={}
exons=defaultdict(list)
all_genes=defaultdict(list)
for line in (a.rna_data/"gencode.vM10.annotation.gtf").open():
    if line.startswith("#"):
        continue
    f=line.rstrip("\n").split("\t")
    if f[2] not in ("gene","exon"):continue
    attrs=dict(re.findall(r'([A-Za-z_]+) "([^"]+)"',f[-1]))
    name=attrs["gene_name"]; gid=attrs["gene_id"]
    chrom=f[0]; start=int(f[3])-1; end=int(f[4]); strand=f[6]
    if f[2]=="gene":
        all_genes[chrom].append((start,end,strand,gid))
        if name in targets:
            assert name not in genes
            genes[name]=(chrom,start,end,strand,gid)
    elif name in targets:
        exons[gid].append((start,end))
assert set(genes)==set(targets)

def merge(regions):
    output=[]
    for l,r in sorted(regions):
        if output and l<=output[-1][1]:
            output[-1]=(output[-1][0],max(r,output[-1][1]))
        else:output.append((l,r))
    return output

def any_overlap(blocks,regions):
    return any(max(l,a)<min(r,b) for l,r in blocks for a,b in regions)

samples=list(csv.DictReader((a.tables/"public_rnaseq_biology.tsv").open(),delimiter="\t"))
rows=[]
for sample in samples:
    if sample["stage"]!="adult":continue
    name=sample["public_name"]
    with pysam.AlignmentFile(a.rna_data/"aligned"/f"{name}_Aligned.sortedByCoord.out.bam","rb") as bam:
        for target,(chrom,start,end,strand,gid) in genes.items():
            same_strand_overlap=[(l,r) for l,r,s,g in all_genes[chrom]
                                 if g!=gid and s==strand and max(l,start)<min(r,end)]
            opposite_overlap=[(max(l,start),min(r,end)) for l,r,s,g in all_genes[chrom]
                              if g!=gid and s!=strand and max(l,start)<min(r,end)]
            exon_union=merge(exons[gid])
            valid_blocks=defaultdict(list)
            spliced=set()
            antisense=set()
            antisense_opposite_overlap=set()
            for read in bam.fetch(chrom,start,end):
                if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_qcfail:
                    continue
                if not read.has_tag("NH") or read.get_tag("NH")!=1:continue
                if read.is_read1==read.is_read2:continue
                # Ribo-Zero stranded first-strand library: read1 antisense,
                # read2 sense to the source RNA (Salmon detects ISR).
                source_strand="+" if (read.is_read1 and read.is_reverse) or (read.is_read2 and not read.is_reverse) else "-"
                blocks=read.get_blocks()
                if not any_overlap(blocks,[(start,end)]):continue
                if source_strand!=strand:
                    antisense.add(read.query_name)
                    if any_overlap(blocks,opposite_overlap):
                        antisense_opposite_overlap.add(read.query_name)
                    continue
                valid_blocks[read.query_name].extend(blocks)
                if any(op==3 for op,length in read.cigartuples):
                    spliced.add(read.query_name)
            retained={q:bs for q,bs in valid_blocks.items() if not any_overlap(bs,same_strand_overlap)}
            exon_fragments=sum(any_overlap(bs,exon_union) for bs in retained.values())
            rows.append(dict(sample=name,condition=sample["condition"],age_days=sample["age_days"],sex=sample["sex"],
              gene_symbol=target,gene_id=gid,chrom=chrom,start=start,end=end,strand=strand,
              n_same_strand_overlapping_gene_regions=len(same_strand_overlap),
              n_fragments_gene_body=len(retained),n_exon_any_fragments=exon_fragments,
              n_intronic_only_fragments=len(retained)-exon_fragments,
              n_spliced_fragments=len(spliced.intersection(retained)),
              n_antisense_fragments=len(antisense),
              n_antisense_opposite_gene_overlap_fragments=len(antisense_opposite_overlap),
              n_ambiguous_same_strand_fragments=len(valid_blocks)-len(retained)))
with (a.tables/"adult_targeted_gene_body_counts.tsv").open("w") as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t")
    w.writeheader();w.writerows(rows)
print(len(rows),"sample/gene observations")
