# investigations/polycomb/code/mask_verify.py
"""Validate the spot-level reader and split alignment against pysam and the core C++ counter."""
import json
from itertools import islice
import subprocess

import numpy as np
import pandas as pd
import pysam

from mask_compare import (BIN, CACHE, FIELDS, PANEL, READER, SPOT, STORE, TAB, align,
                          cmdline, endpoints, hash_file, inspect, read, verify_indices, write)
from checkpoint_me3 import PACK, DT


def reference(source):
    pairs=[]
    with pysam.AlignmentFile(str(source),'r') as f:
        for a in f:
            b=next(f)
            if a.is_read2:
                a,b=b,a
            assert a.query_name==b.query_name and a.is_read1 and b.is_read2
            assert a.is_proper_pair==b.is_proper_pair
            spot=int(a.query_name)
            if a.is_proper_pair:
                assert a.reference_name==b.reference_name
                contigs={f'chr{j}':j for j in range(1,20)}
                contigs.update(chrX=20,chrY=21,chrM=22)
                chrom=contigs.get(a.reference_name,23)
                pairs.append([spot,a.reference_start,b.reference_start,a.reference_length,b.reference_length,
                    chrom,min(a.mapping_quality,b.mapping_quality),int(not a.is_reverse),3])
            else:
                n=int(not a.is_unmapped)+int(not b.is_unmapped)
                pairs.append([spot,0,0,0,0,0,0,0,n])
    return np.array([tuple(p) for p in pairs],dtype=SPOT)


def test():
    root=CACHE/'pilot'
    root.mkdir(exist_ok=True)
    subject=read(PANEL).run_accession.iat[0]
    trim=json.loads((STORE/(subject+'_trim.json')).read_text())
    paths=[]
    for mate in [1,2]:
        src=CACHE/subject/f'trimmed{mate}.fq'
        assert hash_file(src)==trim['trimmed'][mate-1]
        dest=root/f'mate{mate}.fq'
        with src.open('rb') as stream,dest.open('wb') as out:
            out.writelines(islice(stream,20000))
        paths.append(dest)
    summary=[]
    for name,ref in verify_indices().items():
        sam=root/(name+'.sam')
        cmd=[BIN/'bowtie2','-p',1,'--dovetail','--phred33','--seed',1,'-x',ref,'-1',paths[0],'-2',paths[1]]
        with sam.open('wb') as f:
            subprocess.run(cmdline(cmd),stdout=f,check=True)
        full=root/(name+'.bin')
        out=subprocess.run(cmdline([READER,sam,full]),check=True,text=True,stdout=subprocess.PIPE)
        stats=dict(zip(FIELDS,[int(v) for v in out.stdout.split()],strict=True))
        d=np.fromfile(full,SPOT)
        inspect(d,5000,stats)
        np.testing.assert_array_equal(d,reference(sam))
        prior=root/(name+'.core')
        subprocess.run(cmdline([PACK,sam,prior]),check=True)
        y=np.fromfile(prior,DT)
        q=d[(d['ch']>=1)&(d['ch']<=19)]
        left,end=endpoints(q)
        keys=('left','span','ch','mapq','fwd_r1')
        z=[left,end-left,q['ch'],q['mapq'],q['forward']]
        for field,values in zip(keys,z,strict=True):
            np.testing.assert_array_equal(y[field],values)
        parts=[]
        for offset,n in [(0,1732),(1732,3268)]:
            p=root/f'{name}_part{offset}.bin'
            align(paths,p,name,ref,n,offset,1)
            parts.append(np.fromfile(p,SPOT))
        np.testing.assert_array_equal(d,np.concatenate(parts))
        summary.append(dict(reference=name,run=subject,pairs=len(d),pysam=len(d),core_parser=len(y),
                    split=len(d),mate1=hash_file(paths[0]),mate2=hash_file(paths[1]),binary=hash_file(full),
                    spot_counter=hash_file(READER),core_counter=hash_file(PACK),**stats))
    frame=pd.DataFrame(summary)
    print(frame.to_string(index=False))
    write(frame,TAB/'mask_h3k27_parser.tsv')


if __name__=='__main__':
    test()
