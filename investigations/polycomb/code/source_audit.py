# investigations/polycomb/code/source_audit.py
"""Verify archive checks, contiguous alignment blocks and delivered profiles during closeout.

This script audits the two completed external cohorts. The three matched
Shipman and thirteen paired-reference controls have their own audits.
No transfer is initiated and the original archive is not required again.
"""
import argparse
import json
import os
from pathlib import Path
import re

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

from common import hash_file,read,write

HERE=Path(os.environ['PC'])
OUTPUT=HERE/'results'
FILES=Path(os.environ['PCWORK'])


def archive_logs(study):
    """Identify the actual logged archive, byte count, MD5 and vdb-validate result."""
    found={}
    for f in sorted((HERE/'logs').glob('*.log')):
        with f.open(errors='replace') as h:
            start=[h.readline() for _ in range(3)]
            if study=='normal':
                relevant='parmar_align.py' in start[2] or 'parmar_metadata.py' in start[2]
            else:
                relevant='CONWAY_REFERENCE=full' in start[2] and (
                    'conway_align.py' in start[2] or 'conway_interleaved.py' in start[2])
            if not relevant:
                continue
            contents=h.read()
        for run in re.findall(r"'(SRR\d+)\.sra' is consistent",contents):
            matches=re.findall(run+r'\.sra (\d+) ([a-f0-9]{32})',contents)
            assert len(matches)==1,(run,f,matches)
            size,md5=matches[0]
            found.setdefault(run,[]).append(dict(archive_bytes=int(size),md5=md5,validation_log=f.name))
    return found


def check_archive(data,run,md5,size):
    records=data[run]
    assert all(x['archive_bytes']==size and x['md5']==md5 for x in records),run
    return records[-1]


def check_parts(parts,n):
    assert len(parts)>0 and n>0
    total=0
    for x in parts:
        assert x['offset']==total and x['number']>0
        total+=x['number']
        assert re.fullmatch('[a-f0-9]{64}',x['sha'])
    assert total==n


def file_check(folder,run,h,n):
    path=folder/(run+'.parquet')
    assert hash_file(path)==h and pq.ParquetFile(path).metadata.num_rows==n
    return dict(path=path,rows=n,sha256=h)


def normal():
    inputs=read(OUTPUT/'parmar_libraries.tsv')
    profile=read(OUTPUT/'parmar_complete.tsv').set_index('accession',verify_integrity=True)
    assert len(profile)==len(inputs)==4 and set(profile.index)==set(inputs.accession)
    proved=archive_logs('normal')
    rows=[]
    for r in inputs.itertuples(index=False):
        run=r.accession
        stamp=check_archive(proved,run,r.md5,r.size)
        x=json.loads((OUTPUT/(run+'_parmar.json')).read_text())
        parts=json.loads((OUTPUT/(run+'_parmar_parts.json')).read_text())
        assert x['age']==r.stage and x['rep']==r.rep and x['input_pairs']==r.reads
        assert x['label']==r.label and x['source_md5']==r.md5
        out=file_check(FILES/'parmar',run,x['sha'],x['autosomes'])
        last=pieces=0
        for j,k in enumerate(parts,1):
            assert k['accession']==run and k['part']==j and k['stage']==r.stage
            t=k['trim']
            left,right=t['bounds']
            assert left==last+1 and right>=left
            assert t['pre']['total_reads']==2*(right-last) and t['pre']['total_bases']==202*(right-last)
            assert t['post']['total_reads']==2*k['all_pairs']
            check_parts(k['units'],k['all_pairs'])
            for v in k['units']:
                assert v['number']==v['all_pairs']
            pieces+=len(k['units'])
            last=right
        assert last==r.reads and profile.at[run,'sha']==x['sha']
        for metric in ['all_pairs','proper','autosomes','mapq30','sex_x','sex_y','disagree_tlen']:
            assert x[metric]==sum(v[metric] for k in parts for v in k['units'])==profile.at[run,metric]
        rows.append(dict(run=run,age=r.stage,rep=r.rep,raw=last,selected=last,post_trim=x['all_pairs'],
                     intervals=len(parts),alignments=pieces,passing=x['mapq30'],**stamp,**out))
    return pd.DataFrame(rows)


def ev():
    base=FILES/'conway/full'
    assert os.environ['CONWAY_REFERENCE']=='full'
    profiles=read(OUTPUT/'conway_ev_available.tsv').set_index('run',verify_integrity=True)
    n=len(profiles)
    assert n in [13,14]
    source=read(OUTPUT/'conway_libraries.tsv').iloc[:n]
    assert source.run_accession.tolist()==list(profiles.index)
    proved=archive_logs('ev')
    rows=[]
    samples=[]
    for r in source.itertuples(index=False):
        run=r.run_accession
        stamp=check_archive(proved,run,r.md5,r.bytes)
        notes=base/'read_meta'
        t=json.loads((notes/(run+'_trim.json')).read_text())
        x=json.loads((notes/(run+'_complete.json')).read_text())
        sections=json.loads((notes/(run+'_blocks.json')).read_text())
        assert t['md5']==x['source_md5']==r.md5 and t['run']==x['run']==run
        assert t['seed']==64863 and t['strata']==16 and x['profile']=='full'
        assert x['reference_sha']==hash_file(OUTPUT/'conway_full_reference.tsv')
        assert t['n']==x['selected']==2_000_000 and t['after_pairs']==x['used']
        assert x['gsm']==r.gsm and x['input']==r.input_gsm and x['sample']==r.sample_accession
        out=file_check(base/'aligned',run,x['sha256'],x['autosomes'])
        assert out['sha256']==profiles.at[run,'sha256'] and x['autosomes']==profiles.at[run,'autosomes']
        for species in ['mouse','fly']:
            parts=[a for a in sections['parts'] if a['species']==species]
            check_parts(parts,x['used'])
            assert sum(x[species+'_'+k] for k in ['mapped','suppressed','unaligned'])==x['used']
            for k in ['mapped','suppressed','unaligned','disagree_tlen']:
                assert x[species+'_'+k]==sum(part[k] for part in parts)
        assert x['mouse_only']==x['mouse_mapped']-x['both_unique']-x['mouse_unique_fly_suppressed']
        assert x['fly_only']==x['fly_mapped']-x['both_unique']-x['fly_unique_mouse_suppressed']
        assert x['autosomes']==x['mouse_only']-sum(x['mouse_'+k] for k in ['X','Y','mt','other'])
        sizes=np.zeros(16,dtype=int)
        last=0
        for j,left,right in t['ranges']:
            # Independently derive the endpoints of the floor-partitioned strata.
            assert j*r.read_count//16 < left <= right <= (j+1)*r.read_count//16
            assert left>last
            last=right
            sizes[j]+=right-left+1
            samples.append(dict(run=run,stratum=j,start=left,end=right,n=right-left+1))
        assert np.all(sizes==125_000)
        for one in ['selected','trimmed']:
            assert len(t[one])==2 and all(re.fullmatch('[a-f0-9]{64}',v) for v in t[one])
        rows.append(dict(run=run,gsm=r.gsm,cell=r.cell,mark=r.mark,rep=r.rep,raw=r.read_count,
                 selected=int(sizes.sum()),post_trim=x['used'],intervals=len(t['ranges']),
                 alignments=len(sections['parts']),fly_only=x['fly_only'],paired=profiles.at[run,'paired'],
                 selected_1=t['selected'][0],selected_2=t['selected'][1],
                 trimmed_1=t['trimmed'][0],trimmed_2=t['trimmed'][1],**stamp,**out))
    write(pd.DataFrame(samples),OUTPUT/'conway_ev_ranges.tsv')
    return pd.DataFrame(rows)


if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('study',choices=['normal','ev'])
    study=a.parse_args().study
    z=normal() if study=='normal' else ev()
    prefix='parmar' if study=='normal' else 'conway_ev'
    write(z,OUTPUT/(prefix+'_integrity.tsv'))
    print(z[['run','raw','selected','post_trim','rows','validation_log']].to_string(index=False))
    print('Reconciled',len(z),'libraries',z.raw.sum(),'original pairs',z.selected.sum(),
          'selected',z.post_trim.sum(),'after trim',z.rows.sum(),'autosomal fragments')

