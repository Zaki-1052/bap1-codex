#!/usr/bin/env python
# research/investigations/rna/dnmt3a_isoform_junctions.py
"""Adult splice evidence for distinct Dnmt3a full-length coding isoforms."""
import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path
import pysam

p=argparse.ArgumentParser()
p.add_argument("rna_data",type=Path)
p.add_argument("out",type=Path)
a=p.parse_args()
exons=defaultdict(list)
orfs=defaultdict(int)
start_codons=defaultdict(list)
stop_codons=defaultdict(list)
meta={}
for line in (a.rna_data/"gencode.vM10.annotation.gtf").open():
    if 'gene_name "Dnmt3a"' not in line:
        continue
    f=line.rstrip("\n").split("\t")
    if f[2]=="gene":
        continue
    attributes=dict(re.findall(r'([A-Za-z_]+) "([^"]+)"',f[-1]))
    tid=attributes["transcript_id"]
    left,right=int(f[3])-1,int(f[4])
    if f[2]=="transcript":
        meta[tid]=attributes
    elif f[2]=="exon":
        exons[tid].append((left,right))
    elif f[2]=="CDS":
        orfs[tid]+=right-left
    elif f[2]=="start_codon":
        start_codons[tid].append((left,right))
    elif f[2]=="stop_codon":
        stop_codons[tid].append((left,right))
long=[tid for tid in exons if orfs[tid]==908*3 and start_codons[tid] and stop_codons[tid]]
short=[tid for tid in exons if orfs[tid]==689*3 and start_codons[tid] and stop_codons[tid]]
assert set(long)=={"ENSMUST00000020991.14","ENSMUST00000174817.7"}
assert set(short)=={"ENSMUST00000172689.7","ENSMUST00000111186.7"}
# RNA splicing evidence linking the long-specific upstream coding sequence
# or alternate short-promoter first exon into the shared coding exon.
diagnostic_long=(3873428,3895542)
diagnostic_short=(3891860,3895542)
juncs=defaultdict(set)
for tid,regions in exons.items():
    regions.sort()
    for left,right in zip(regions[:-1],regions[1:]):
        juncs[(left[1],right[0])].add(tid)
assert set(long).issubset(juncs[diagnostic_long]) and set(short).isdisjoint(juncs[diagnostic_long])
assert juncs[diagnostic_short] == set(short)
# All junctions lying in the annotated full-length transcript families.
# Common junctions cannot distinguish isoforms and are retained as reference.
long_juncs={j for j,ids in juncs.items() if ids & set(long) and not ids & set(short)}
short_juncs={j for j,ids in juncs.items() if ids & set(short) and not ids & set(long)}
common_juncs={j for j,ids in juncs.items() if ids & set(long) and ids & set(short)}
# Some family-exclusive junctions are shared with incomplete/noncoding
# annotated transcripts. Report these separately from strict diagnostics.
strict_long={j for j,ids in juncs.items() if ids and ids.issubset(long)}
strict_short={j for j,ids in juncs.items() if ids and ids.issubset(short)}
metadata=list(csv.DictReader((a.out/"public_rnaseq_biology.tsv").open(),delimiter="\t"))
annot_rows=[]
for tid in meta:
    annot_rows.append(dict(transcript_id=tid,transcript_name=meta[tid]["transcript_name"],
                           transcript_type=meta[tid]["transcript_type"],coding_aa_annotated=orfs[tid]//3,
                           complete_start_stop=bool(start_codons[tid] and stop_codons[tid]),
                           long_full_length=tid in long,short_full_length=tid in short))
junction_rows=[]
for j,ids in sorted(juncs.items()):
    junction_rows.append(dict(chrom="chr12",intron_start=j[0],intron_end=j[1],
                              transcript_ids=",".join(sorted(ids)),
                              diagnostic_long=j==diagnostic_long,diagnostic_short=j==diagnostic_short,
                              strict_long=j in strict_long,strict_short=j in strict_short,
                              long_family=j in long_juncs,short_family=j in short_juncs,
                              common=j in common_juncs))
rows=[]
for sample in metadata:
    if sample["stage"]!="adult":continue
    name=sample["public_name"]
    star={}
    with (a.rna_data/"aligned"/f"{name}_SJ.out.tab").open() as f:
        for l in f:
            chrom,start,end,strand,motif,annotated,unique,multi,overhang=l.split()
            j=(int(start)-1,int(end))
            if chrom=="chr12" and j in juncs:
                star[j]=int(unique)
    sets=defaultdict(set)
    with pysam.AlignmentFile(a.rna_data/"aligned"/f"{name}_Aligned.sortedByCoord.out.bam","rb") as bam:
        for read in bam.fetch("chr12", min(x[0] for x in juncs),max(x[1] for x in juncs)):
            if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_qcfail:
                continue
            if not read.has_tag("NH") or read.get_tag("NH")!=1:continue
            pos=read.reference_start
            for op,length in read.cigartuples:
                j=(pos,pos+length)
                if op==3 and j in juncs:
                    sets[j].add(read.query_name)
                if op in (0,2,3,7,8):pos+=length
    def num_fragments(js):
        return len(set().union(*(sets[j] for j in js)))
    rows.append(dict(sample=name,condition=sample["condition"],age_days=sample["age_days"],sex=sample["sex"],
                     long_diagnostic_STAR=star.get(diagnostic_long,0),
                     short_diagnostic_STAR=star.get(diagnostic_short,0),
                     long_diagnostic_BAM_fragments=len(sets[diagnostic_long]),
                     short_diagnostic_BAM_fragments=len(sets[diagnostic_short]),
                     strict_long_BAM_fragments=num_fragments(strict_long),
                     strict_short_BAM_fragments=num_fragments(strict_short),
                     shared_BAM_fragments=num_fragments(common_juncs)))
for file,data in (("dnmt3a_transcript_annotation",annot_rows),("dnmt3a_junction_annotation",junction_rows),
                  ("dnmt3a_isoform_junctions_per_sample",rows)):
    with (a.out/f"{file}.tsv").open("w") as f:
        writer=csv.DictWriter(f,fieldnames=list(data[0]),delimiter="\t")
        writer.writeheader()
        writer.writerows(data)
print("Long full-coding transcripts",long)
print("Short full-coding transcripts",short)
print(len(strict_long),"strict long junctions",len(strict_short),"strict short junctions")
