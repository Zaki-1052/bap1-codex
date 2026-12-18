#!/usr/bin/env python
# research/investigations/rna/tet_isoform_junctions.py
"""Adult TET1/TET3 5' RNA features from STAR BAM and splice tables.

GENCODE vM10 contains the canonical mouse Tet1 2039-aa transcript but
not the documented 1386-aa short form. Hence Tet1 long-specific upstream
CDS and junction relative to downstream CDS are proxies, not direct short
transcript abundance. Tet3 full-length/short are both annotation-supported.
"""
import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path
import pysam
import numpy as np

p=argparse.ArgumentParser()
p.add_argument("rna_data",type=Path)
p.add_argument("out",type=Path)
a=p.parse_args()
tx=defaultdict(lambda:defaultdict(list))
metadata={}
for line in (a.rna_data/"gencode.vM10.annotation.gtf").open():
    if not any(f'gene_name "{g}"' in line for g in ("Tet1","Tet2","Tet3")):
        continue
    f=line.rstrip("\n").split("\t")
    if f[2]=="gene":continue
    attrs=dict(re.findall(r'([A-Za-z_]+) "([^"]+)"',f[-1]))
    name=attrs["transcript_id"]
    tx[name][f[2]].append((int(f[3])-1,int(f[4])))
    if f[2]=="transcript":
        metadata[name] = dict(gene=attrs["gene_name"],chrom=f[0],strand=f[6],
                              transcript_name=attrs["transcript_name"],
                              transcript_type=attrs["transcript_type"])
for data in tx.values():
    for regions in data.values():
        regions.sort()
ann=[]
for name,values in metadata.items():
    ann.append(dict(transcript_id=name,**values,coding_aa=sum(r-l for l,r in tx[name]["CDS"])//3,
                    complete_start_stop=bool(tx[name]["start_codon"] and tx[name]["stop_codon"])))
tet1_long="ENSMUST00000174189.1"
tet1_alt_long="ENSMUST00000050826.13"
tet3_long="ENSMUST00000186548.6"
tet3_short="ENSMUST00000089622.10"
assert sum(r-l for l,r in tx[tet1_long]["CDS"])//3==2039
assert sum(r-l for l,r in tx[tet3_long]["CDS"])//3==1803
assert sum(r-l for l,r in tx[tet3_short]["CDS"])//3==1668
def junctions(name):
    ex=tx[name]["exon"]
    return {(a[1],b[0]) for a,b in zip(ex[:-1],ex[1:])}
# Tet1 reverse strand long coding exon (5' genomic high) to next exon.
tet1_cds=sorted(tx[tet1_long]["CDS"],reverse=True)
tet1_upstream_cds=[tet1_cds[0]]
tet1_downstream_cds=tet1_cds[2:]
tet1_long_junction=(62864861,62878151)
assert tet1_long_junction in junctions(tet1_long) & junctions(tet1_alt_long)
tet1_downstream_junctions={j for j in junctions(tet1_long) if j[1] < tet1_long_junction[0]}
# Tet3 both complete coding transcripts share the acceptor but have
# different alternative 5' exons. Primary literature defines lengths above.
tet3_long_junction=(83441273,83454749)
tet3_short_junction=(83441273,83441549)
assert tet3_long_junction in junctions(tet3_long)-junctions(tet3_short)
assert tet3_short_junction in junctions(tet3_short)-junctions(tet3_long)
tet3_shared_junctions=junctions(tet3_long)&junctions(tet3_short)
feature_groups={
    "Tet1_long_CDS":("chr10",tet1_upstream_cds),
    "Tet1_downstream_CDS":("chr10",tet1_downstream_cds),
}
jgroups={
    "Tet1_long_junction":("chr10",{tet1_long_junction}),
    "Tet1_downstream_junctions":("chr10",tet1_downstream_junctions),
    "Tet3_long_junction":("chr6",{tet3_long_junction}),
    "Tet3_short_junction":("chr6",{tet3_short_junction}),
    "Tet3_shared_junctions":("chr6",tet3_shared_junctions),
}
rows=[]
feature_rows=[]
for group,(chrom,features) in feature_groups.items():
    for l,r in features:
        feature_rows.append(dict(feature_group=group,chrom=chrom,start=l,end=r,
                                 feature_type="CDS"))
for group,(chrom,features) in jgroups.items():
    for l,r in sorted(features):
        feature_rows.append(dict(feature_group=group,chrom=chrom,start=l,end=r,
                                 feature_type="splice_intron"))
samples=list(csv.DictReader((a.out/"public_rnaseq_biology.tsv").open(),delimiter="\t"))
for sample in samples:
    if sample["stage"]!="adult":continue
    name=sample["public_name"]
    features=defaultdict(int)
    jreads=defaultdict(set)
    star=defaultdict(int)
    selected={(chrom,j):group for group,(chrom,js) in jgroups.items() for j in js}
    with (a.rna_data/"aligned"/f"{name}_SJ.out.tab").open() as f:
        for line in f:
            chrom,l,r,strand,motif,annotated,unique,multi,overhang=line.split()
            j=(int(l)-1,int(r))
            if (chrom,j) in selected:
                star[selected[(chrom,j)]]+=int(unique)
    with pysam.AlignmentFile(a.rna_data/"aligned"/f"{name}_Aligned.sortedByCoord.out.bam","rb") as bam:
        for gene in ("Tet1","Tet3"):
            tids=[tid for tid,info in metadata.items() if info["gene"]==gene]
            chrom=metadata[tids[0]]["chrom"]
            starts=[l for tid in tids for l,r in tx[tid]["exon"]]
            ends=[r for tid in tids for l,r in tx[tid]["exon"]]
            for read in bam.fetch(chrom,min(starts),max(ends)):
                if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_qcfail:
                    continue
                if not read.has_tag("NH") or read.get_tag("NH")!=1:continue
                if chrom=="chr10":
                    for start,end in read.get_blocks():
                        for group,(_,segments) in feature_groups.items():
                            features[group]+=sum(max(min(end,r)-max(start,l),0) for l,r in segments)
                pos=read.reference_start
                for op,length in read.cigartuples:
                    j=(pos,pos+length)
                    if op==3 and (chrom,j) in selected:
                        jreads[selected[(chrom,j)]].add(read.query_name)
                    if op in (0,2,3,7,8):pos+=length
    row={"sample":name,"condition":sample["condition"],"age_days":sample["age_days"],"sex":sample["sex"]}
    for group,(chrom,segments) in feature_groups.items():
        row[group+"_depth"]=features[group]/sum(r-l for l,r in segments)
    for group in jgroups:
        row[group+"_BAM_fragments"]=len(jreads[group])
        row[group+"_STAR_junction_sum"]=star[group]
    rows.append(row)
for name,data in (("tet_isoform_annotation",ann),("tet_isoform_features",feature_rows),
                  ("tet_isoform_per_library",rows)):
    with (a.out/f"{name}.tsv").open("w") as f:
        writer=csv.DictWriter(f,fieldnames=list(data[0]),delimiter="\t")
        writer.writeheader()
        writer.writerows(data)
