# investigations/polycomb/code/within_rna_counts.py
"""Reassign already verified strict intronic RNA pairs to the same 25 kb chromatin blocks."""
import argparse
from datetime import datetime,timezone
import json
from pathlib import Path
import shlex
import subprocess

import numpy as np
import pandas as pd
import pysam

from helpers import AUTO,COLUMNS,R,RET,TAB,W,counts,find_overlaps,hash_file,read,write
from window_rna import LIBS,bam_sources

LONG=R/'investigations/long_genes'
ORIGINAL=LONG/'results'
PROGRAM=W/'retained/long_genes/intron_pairs'
PRIOR_SAF=W/'retained/long_genes/intron.saf'
STORE=RET/'within_rna'
STORE.mkdir(exist_ok=True)
SAF=STORE/'within.saf'
PROOF=TAB/'within_rna_source.json'
LABELS=['sense','opposite','no_clip_or_insertion','overlap']


def utc():
    return datetime.now(timezone.utc).isoformat()


def saved(path,report):
    stage=path.with_suffix('.unfinished')
    stage.write_text(json.dumps(report,indent=2)+'\n')
    stage.replace(path)


def parent_annotation():
    f=read(ORIGINAL/'intron_pairs_depth.tsv')
    assert f.saf_sha.nunique()==f.program_sha.nunique()==1
    assert f.saf_sha.iat[0]==hash_file(PRIOR_SAF)
    assert f.program_sha.iat[0]==hash_file(PROGRAM)
    assert hash_file(LONG/'intron_pairs.cpp')=='31773eb5892fd67efbdd54568d0820796ff51a1a8563feb3f4442ebb9c79b656'
    raw=read(PRIOR_SAF)
    assert raw.equals(read(ORIGINAL/'intron.saf.gz'))
    assert raw.columns.tolist()==['GeneID','Chr','Start','End','Strand']
    x=raw.set_axis(['decile_id','chrom','start','end','strand'],axis=1).copy()
    x['start']-=1
    x['id']=x.decile_id.str.rsplit('_',n=1).str[0]
    assert np.all(counts(x,x)==1) and np.all(x.start<x.end)
    assert x.chrom.isin(AUTO).all()
    lengths=read(ORIGINAL/'intron_regions.tsv.gz').set_index('GeneID')
    a=x.assign(bp=x.end-x.start).groupby('decile_id').bp.sum()
    assert len(a)==len(lengths)
    np.testing.assert_array_equal(a,lengths.loc[a.index,'length'])
    return x


def build():
    old=parent_annotation()
    d=read(TAB/'me1_blocks_positions.tsv.gz')
    p=read(TAB/'me1_blocks_parts.tsv.gz')
    p=p[p.id.isin(d.loc[d.expressed,'id'])].reset_index(drop=True)
    strands=d.set_index('block').loc[p.block,'strand'].to_numpy()
    assert np.all(counts(p,p)==1)
    i,j=find_overlaps(old,p).T
    agree=(old.id.to_numpy()[i]==p.id.to_numpy()[j])&(old.strand.to_numpy()[i]==strands[j])
    print('piece overlaps',len(i),'same ID and strand',agree.sum(),flush=True)
    i=i[agree];j=j[agree]
    a=np.maximum(old.start.to_numpy()[i],p.start.to_numpy()[j])
    b=np.minimum(old.end.to_numpy()[i],p.end.to_numpy()[j])
    assert (a<b).all()
    clipped=pd.DataFrame(dict(row=i,block=p.block.to_numpy()[j],start=a,end=b)).sort_values(['row','start'])
    # Split old SAF rows without merging across any pre-existing boundary.
    # Block -1 denotes all remaining sequence within the original decile.
    parts=[]
    groups=clipped.groupby('row').indices
    arr=clipped[['start','end','block']].to_numpy()
    for index,row in enumerate(old.itertuples(index=False)):
        begin=row.start
        for k in groups.get(index,[]):
            left,right,block=arr[k]
            assert begin<=left<right<=row.end
            if begin<left:
                parts.append((index,begin,left,-1))
            parts.append((index,left,right,block))
            begin=right
        if begin<row.end:
            parts.append((index,begin,row.end,-1))
    t=pd.DataFrame(parts,columns=['input','start','end','block'])
    for field in ['id','decile_id','chrom','strand']:
        t[field]=old[field].to_numpy()[t.input.to_numpy()]
    t['bp']=t.end-t.start
    assert t.bp.gt(0).all() and np.all(counts(t,t)==1)
    np.testing.assert_array_equal(t.groupby('input').bp.sum(),old.end-old.start)
    t['label']=t.decile_id+'__'+t.block.astype(str)
    assert t.label.nunique()==t[['decile_id','block']].drop_duplicates().shape[0]
    code=t[['label','chrom','start','end','strand']].copy()
    code['start']+=1
    code.columns=['GeneID','Chr','Start','End','Strand']
    write(code,SAF)
    write(t,TAB/'within_rna_parts.tsv.gz')
    z=t.groupby(['label','id','decile_id','block']).bp.sum().reset_index()
    assert z.label.is_unique
    z['unchanged']=z.groupby('decile_id').label.transform('size').eq(1)
    write(z,TAB/'within_rna_units.tsv.gz')
    units=z[z.block.ge(0)].groupby('block').bp.sum().reindex(d.block,fill_value=0)
    np.testing.assert_array_equal(units.values,clipped.assign(bp=clipped.end-clipped.start).groupby('block').bp.sum().reindex(d.block,fill_value=0))
    assert np.all(units.to_numpy()<=d.bp.to_numpy())
    u=d[['id','name','chrom','block','strand','start','end','bp','expressed','internal']].copy()
    u['intron_bp']=units.to_numpy()
    u['fraction']=u.intron_bp/u.bp
    write(u,TAB/'within_rna_blocks.tsv.gz')
    a=u[u.expressed&u.internal]
    print('unchanged deciles',z.unchanged.sum(),'all original',old.decile_id.nunique(),flush=True)
    for threshold in [1,5000,10000,15000]:
        ok=a[a.intron_bp>=threshold]
        print('bp',threshold,'blocks',len(ok),'genes',ok.id.nunique(),'two blocks',(ok.groupby('id').size()>=2).sum(),flush=True)
    info=dict(program=str(PROGRAM),binary_sha=hash_file(PROGRAM),source_sha=hash_file(LONG/'intron_pairs.cpp'),
              original_saf=hash_file(PRIOR_SAF),saf=str(SAF),saf_sha=hash_file(SAF),rows=len(t),units=len(z),
              uncut=int(z.unchanged.sum()),parts_sha=hash_file(TAB/'within_rna_parts.tsv.gz'),
              units_sha=hash_file(TAB/'within_rna_units.tsv.gz'),blocks_sha=hash_file(TAB/'within_rna_blocks.tsv.gz'))
    saved(PROOF,info)


def reference():
    info=json.loads(PROOF.read_text())
    assert info['binary_sha']==hash_file(PROGRAM) and info['saf_sha']==hash_file(SAF)
    assert info['units_sha']==hash_file(TAB/'within_rna_units.tsv.gz')
    assert info['blocks_sha']==hash_file(TAB/'within_rna_blocks.tsv.gz')
    q=read(TAB/'within_rna_units.tsv.gz')
    depth=read(ORIGINAL/'intron_pairs_depth.tsv').set_index('sample').loc[LIBS]
    assert depth.program_sha.eq(info['binary_sha']).all() and depth.saf_sha.eq(info['original_saf']).all()
    assert len(q)==info['units']
    prior={k:read(ORIGINAL/f'intron_pairs_{k}.tsv.gz').set_index('GeneID') for k in LABELS}
    libs,bams,hashes=bam_sources()
    assert libs.index.tolist()==LIBS
    return info,q,depth,prior,bams,hashes


def measure(k,paths,d,unit,ref,prior,bams,hashes):
    name=LIBS[k]
    old=ref.loc[name]
    bam=bams[name]
    digest=hashes.at[bam.name,'sha256']
    prefix=STORE/name
    raw=prefix.with_suffix('.tsv')
    proof=prefix.with_suffix('.json')
    template=dict(sample=name,bam=str(bam),digest=digest,
                  bytes=bam.stat().st_size,segmentation=paths['saf_sha'],binary=paths['binary_sha'])
    assert template['bytes']==old['bytes']
    if proof.is_file():
        saved_info=json.loads(proof.read_text())
        assert all(saved_info[p]==v for p,v in template.items()) and hash_file(raw)==saved_info['sha']
    else:
        cmd=[str(PROGRAM),str(SAF),str(bam)]
        print(utc(),shlex.join(cmd),flush=True)
        assert hash_file(bam)==digest
        tmp=prefix.with_suffix('.counting')
        with tmp.open('wb') as h:
            proc=subprocess.run(cmd,stdout=h,stderr=subprocess.PIPE,text=True,cwd=STORE)
        if proc.returncode:
            print(proc.stderr,flush=True)
            proc.check_returncode()
        n,mapped,eligible,assigned=map(int,proc.stderr.strip().split())
        with pysam.AlignmentFile(str(bam),'rb') as f:
            assert mapped==f.mapped==old.mapped and n==f.mapped+f.unmapped==old.n
        assert assigned<=old.assigned and eligible<=old.eligible
        saved_info=dict(**template,n=n,mapped=mapped,eligible=eligible,assigned=assigned,
                old_assigned=int(old.assigned),sha=hash_file(tmp),command=shlex.join(cmd))
        tmp.replace(raw)
    q=read(raw).set_index('GeneID',verify_integrity=True).loc[unit.label].reset_index(drop=True)
    assert q.shape[0]==len(unit) and q.sense.sum()+q.opposite.sum()==saved_info['assigned']
    assert q.min().min()>=0
    # Every extra boundary can only remove pairs. All original deciles that
    # were retained intact must give exactly the old counts, profile by profile.
    totals=q[LABELS].groupby(unit.decile_id).sum()
    intact=unit.loc[unit.unchanged,'decile_id']
    check=0
    for field,earlier in prior.items():
        benchmark=earlier.loc[totals.index,name]
        assert len(benchmark)==len(earlier)
        assert (totals[field].to_numpy()<=benchmark.to_numpy()).all()
        np.testing.assert_array_equal(totals.loc[intact,field],benchmark.loc[intact])
        check+=len(intact)
    take=unit.block.ge(0)
    output=q.loc[take,LABELS].groupby(unit.loc[take,'block']).sum().reindex(d.block,fill_value=0).reset_index(drop=True)
    assert (output.loc[d.intron_bp.eq(0)]==0).all().all()
    verified=dict(measurements=check,assigned_blocks=int(output.sense.sum()),opposite=int(output.opposite.sum()),
                 unclipped=int(output.no_clip_or_insertion.sum()),n_deciles=len(totals),n_intact=len(intact))
    summary={**saved_info,**verified}
    if not proof.is_file():
        saved(proof,summary)
    else:
        assert saved_info==summary
    print(utc(),name,'original',old.assigned,'new',summary['assigned'],'checks',check,'sense',summary['assigned_blocks'],flush=True)
    return summary,output


def run(mode):
    info,unit,ref,prior,bams,hashes=reference()
    d=read(TAB/'within_rna_blocks.tsv.gz')
    if mode=='step':
        for k,name in enumerate(LIBS):
            if not (STORE/(name+'.json')).is_file():
                measure(k,info,d,unit,ref,prior,bams,hashes)
                print('more',flush=True)
                return
    rows=[];values={k:{} for k in LABELS}
    for k,name in enumerate(LIBS):
        assert (STORE/(name+'.json')).is_file()
        record,output=measure(k,info,d,unit,ref,prior,bams,hashes)
        rows.append(record)
        for field in LABELS:
            values[field][name]=output[field]
    write(pd.DataFrame(rows),TAB/'within_rna_validation.tsv')
    for field in LABELS:
        write(pd.concat([d[['id','block','intron_bp']],pd.DataFrame(values[field])],axis=1),TAB/f'within_rna_{field}.tsv.gz')
    print('finished',flush=True)


if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('stage',choices=['build','step','collect'])
    mode=a.parse_args().stage
    build() if mode=='build' else run(mode)

