# reviews/strand_biology/mismatch.py
"""Examine how CG annotations depart from reference CG locations in GSE159205."""
import collections
import csv
import gzip
import sys
from pathlib import Path

import pysam

store = Path(sys.argv[1])
ref = pysam.FastaFile(sys.argv[2])
for gsm in ["GSM4822609","GSM5963874"]:
    f, = store.glob(gsm+"*")
    coords, labels, miss = collections.Counter(),collections.Counter(), collections.Counter()
    printed = 0
    seq = ref.fetch("chr1")
    with gzip.open(f,"rt") as data:
        next(data)
        for name, sign, chrom, p, x in csv.reader(data,delimiter="\t"):
            if chrom!="1":
                continue
            start = int(p)-1
            for shift in [-1,0,1]:
                j=start+shift
                coords[(shift,seq[j:j+2]=="CG" or seq[j-1:j+1]=="CG")]+=1
            if seq[start:start+2]=="CG" or seq[start-1:start+1]=="CG":
                continue
            labels[x,seq[start]]+=1
            miss[(seq[start-1:start+2])]+=1
            if printed<10:
                print(gsm,p,seq[start-4:start+5],x)
                printed+=1
    print(gsm,coords,labels,miss.most_common(15))
