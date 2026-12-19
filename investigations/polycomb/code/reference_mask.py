# investigations/polycomb/code/reference_mask.py
"""Compare every base recovered from the Bowtie2 index, adjacent lab FASTA and core reference."""
import hashlib
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

from helpers import FA, TAB, AUTO, hash_file, write

INDEX = Path(os.environ.get('MM10_INDEX','/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10'))
LAB = INDEX.with_suffix('.fa')
PROGRAM = Path(os.environ['MARINER']) / 'bin/bowtie2-inspect'


def fasta_records(stream):
    name = None
    line = bytearray()
    for row in stream:
        if row.startswith(b'>'):
            if name:
                yield name, line
            name = row[1:].split()[0].decode()
            line = bytearray()
        else:
            line.extend(row.strip().upper())
    if name:
        yield name,line


def hash_bytes(x):
    return hashlib.sha256(x).hexdigest()


def inspect():
    cmd = [str(PROGRAM),'-a','4096',str(INDEX)]
    print('command',cmd,flush=True)
    results = []
    with pysam.FastaFile(str(LAB)) as lab, pysam.FastaFile(str(FA)) as core:
        assert set(AUTO).issubset(lab.references) and set(AUTO).issubset(core.references)
        print('paths',LAB,FA,flush=True)
        print('chromosomes',len(lab.references),len(core.references),flush=True)
        with subprocess.Popen(cmd,stdout=subprocess.PIPE,bufsize=2**20) as proc:
            for name,found in fasta_records(proc.stdout):
                obs = lab.fetch(name).upper().encode()
                assert len(obs)==len(found)
                q = dict(chrom=name,autosome=name in AUTO,core=name in core.references,bp=len(obs),
                         inspect_N=found.count(b'N'),lab_N=obs.count(b'N'),inspect_sha=hash_bytes(found),
                         lab_sha=hash_bytes(obs),index_matches_lab=(found==obs))
                if name in core.references:
                    other = core.fetch(name).upper().encode()
                    assert len(other)==len(obs)
                    q['core_sha']=hash_bytes(other)
                    u=np.frombuffer(found,'u1')
                    v=np.frombuffer(other,'u1')
                    mask=(u==ord('N'))
                    q['core_N']=int((v==ord('N')).sum())
                    q['new_hard_mask']=int((mask & (v!=ord('N'))).sum())
                    q['mismatch_not_N']=int(((u!=v)&~mask).sum())
                    q['new_hard_prop']=q['new_hard_mask']/q['bp']
                    print(name,q['bp'],'new N',q['new_hard_mask'],'rate',round(q['new_hard_prop'],4),
                          'rest differ',q['mismatch_not_N'],'lab eq index',q['index_matches_lab'],flush=True)
                results.append(q)
            status = proc.wait()
            print('inspect exit',status,flush=True)
            assert status==0 and len(results)==len(lab.references)
    frame=pd.DataFrame(results)
    assert frame.chrom.is_unique and set(AUTO).issubset(frame.chrom)
    write(frame,TAB/'reference_mask_by_chrom.tsv')
    for group,idx in [('autosomes',frame.autosome),('shared',frame.core),('all',frame.chrom.notna())]:
        x=frame[idx]
        v=x[['bp','inspect_N','lab_N','core_N','new_hard_mask','mismatch_not_N']].sum()
        print(group,v.to_dict(),v.inspect_N/v.bp,(v.bp-v.inspect_N)/v.bp,flush=True)
    files=[PROGRAM,LAB,FA,Path(str(LAB)+'.fai'),Path(str(FA)+'.fai'),*sorted(INDEX.parent.glob(INDEX.name+'.*.bt2'))]
    checks=[]
    for f in files:
        sha=hash_file(f)
        checks.append(dict(path=f,sha256=sha,bytes=f.stat().st_size))
        print(f,sha,flush=True)
    hashes=pd.DataFrame(checks)
    write(hashes,TAB/'reference_mask_inputs.tsv')
    original=pd.read_csv(TAB/'conway_reference.tsv',sep='\t')
    mouse=original[original.organism.eq('mouse')]
    assert len(mouse)==6
    observed=hashes.assign(path=hashes.path.astype(str)).set_index('path').loc[mouse.path]
    np.testing.assert_array_equal(observed.sha256,mouse.sha256)
    print('checked all six Conway index files against earlier source hashes',flush=True)
    assert frame.index_matches_lab.all()
    assert (frame.loc[frame.autosome,'mismatch_not_N']==0).all()


if __name__=='__main__':
    inspect()
