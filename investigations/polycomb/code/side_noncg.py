# investigations/polycomb/code/side_noncg.py
"""Recount observed non-CG fractions at the same center and left/right summit windows."""
from window_rna import regions
from anchors import *
from datetime import datetime,timezone
import h5py,pyBigWig,json,argparse

ANC=W/'retained/noncg/pilot'
DIRECT=R/'investigations/noncg'
FILES=read(DIRECT/'results/combined_inputs.tsv')
METHODS=['emseq','wgbs']
SAMPLES=['ctrl_3139','ctrl_3200','mut_3201','mut_3391']
LABELS=['C'+a+b for a in 'ACGT' for b in 'ACGT']+['other']
KIND=['CAC','CAother','CC','CTC','CTother','excluded']
IDX=np.array([1,0,1,1,2,2,2,2,5,5,5,5,4,3,4,4,5],dtype='u1')
DEREF=np.full(256,4,dtype='u1');DEREF[np.array([ord(k) for k in 'ACGT'])]=np.arange(4)
OUTDIR=RET/'noncg'
OUTDIR.mkdir(exist_ok=True)
PUBLIC_SHA=hash_file(DIRECT/'code/pilot_extract.py')
EARLY_SHA=hash_file(DIRECT/'records/pilot_extract_lexical_error.py')

def group_code(seq,p):
    a=seq[p+2]
    with_c=a==1
    b=np.where(with_c,seq[p+3],3-seq[p+1])
    z=np.where(with_c,seq[p+4],3-seq[p])
    return np.where(((a==1)|(a==2))&(b!=2)&(b<4)&(z<4),b*4+z,16)

def literal(text,p):
    t=text[p+2:p+5] if text[p+2]=='C' else text[p:p+3].translate(str.maketrans('ACGT','TGCA'))[::-1]
    return LABELS.index(t) if t in LABELS and t[1]!='G' else 16

def sums(p,c,values,bounds,loc):
    # Sum each library along disjoint atoms of the interval set, then combine by prefix subtraction.
    split=np.searchsorted(p,bounds)
    assert split[0]==0 and split[-1]==len(p)
    window=np.repeat(np.arange(len(split)-1,dtype='i4'),np.diff(split))
    kind=IDX[c]
    ix=window*len(KIND)+kind
    mats=[]
    for v in [None,*values]:
        a=np.bincount(ix,weights=v,minlength=(len(bounds)-1)*len(KIND)).reshape(-1,len(KIND))
        edges=np.vstack([np.zeros(len(KIND)),a.cumsum(axis=0,dtype=float)])
        mats.append(edges[loc[1]]-edges[loc[0]])
    x=np.stack(mats,axis=2)
    assert x.min()>=-1e-6 and (x[:,:,1:]<=x[:,:,:1]+1e-5).all()
    for j in np.linspace(0,len(loc[0])-1,7,dtype=int):
        a,b=split[loc[0][j]],split[loc[1][j]]
        for k,v in enumerate([None,*values]):
            check=np.bincount(kind[a:b],weights=None if v is None else v[a:b],minlength=len(KIND))
            np.testing.assert_allclose(check,x[j,:,k],atol=1e-5)
    return x

def occupied(d):
    ranges=[]
    for a,b in d[['start','end']].sort_values(['start','end']).itertuples(index=False,name=None):
        if ranges and a<=ranges[-1][1]:ranges[-1][1]=max(b,ranges[-1][1])
        else:ranges.append([a,b])
    return np.array(ranges)

def combined(d,seq,text):
    parts=[]
    chrom=d.chrom.iloc[0]
    source=[]
    for row in FILES.itertuples():
        path=P/'new/noncg-combined'/Path(row.path).name
        assert path.stat().st_size==row.size
        bw=pyBigWig.open(str(path))
        assert bw.chroms(chrom)==LENGTHS[chrom] and bw.header()['nBasesCovered']==row.n_covered
        source.append(bw)
    assert [Path(p).stem for p in FILES.path]==['nonCG_ctrl','nonCG_mut']
    for start,end in occupied(d):
        values=np.column_stack([bw.values(chrom,int(start),int(end),numpy=True) for bw in source])
        use=np.isfinite(values).all(axis=1)
        pos=(np.flatnonzero(use)+start).astype('i4')
        if not len(pos):continue
        v=values[use]
        assert v.min()>=0 and v.max()<=1
        code=group_code(seq,pos)
        for i in [0,len(pos)-1,len(pos)//2]:
            assert code[i]==literal(text,int(pos[i]))
            for j,bw in enumerate(source):
                raw=bw.intervals(chrom,int(pos[i]),int(pos[i]+1))
                assert len(raw)==1 and raw[0][0]<=pos[i]<raw[0][1] and raw[0][2]==v[i,j]
        parts.append([pos,code,v[:,0],v[:,1]])
    for b in source:b.close()
    data=[np.concatenate([item[k] for item in parts]) for k in range(4)]
    assert (np.diff(data[0])>0).all()
    return data

def libraries(path,d,method,text):
    span=occupied(d)
    full=[]
    with h5py.File(path,'r') as f:
        assert f.attrs['chromosome']==d.chrom.iloc[0]
        if f.attrs['source_sha']!=PUBLIC_SHA:
            assert int(d.chrom.iloc[0][3:])<10 and f.attrs['source_sha']==EARLY_SHA
        assert f.attrs['contexts'].tolist()==LABELS
        for sid in SAMPLES:
            h=f[f'{method}_{sid}']
            p=h['p'][:]
            assert len(p)==h.attrs['n_obs'] and (np.diff(p)>0).all()
            limits=p.searchsorted(span)
            segments=[slice(int(a),int(b)) for a,b in limits]
            def portion(values):
                return np.concatenate([values[s] for s in segments])
            c=portion(h['c'][:]);v=portion(h['v'][:]);pp=portion(p)
            for j in np.linspace(0,len(pp)-1,31,dtype=int):
                assert c[j]==literal(text,int(pp[j]))
            assert np.isfinite(v).all() and v.min()>=0 and v.max()<=1
            full.append([pp,c,v])
    return full

def shared_arrays(items):
    cells=[a[0] for a in items]
    pos=min(cells,key=len)
    for v in cells:
        j=np.searchsorted(v,pos)
        pos=pos[v[np.minimum(j,len(v)-1)]==pos]
    seq=[];values=[]
    for p,c,v in items:
        ix=np.searchsorted(p,pos)
        np.testing.assert_array_equal(p[ix],pos)
        seq.append(c[ix]);values.append(v[ix])
    for c in seq[1:]:np.testing.assert_array_equal(c,seq[0])
    return pos,seq[0],*values

def execute(source):
    targets=regions()
    outputs=[];audit=[]
    for chrom,d in targets.groupby('chrom'):
        print(datetime.now(timezone.utc).isoformat(),source,chrom,len(d),flush=True)
        out=OUTDIR/f'{source}_{chrom}.parquet'
        meta=OUTDIR/f'{source}_{chrom}.json'
        if meta.exists():
            checked=json.loads(meta.read_text())
            assert checked['script']==hash_file(Path(__file__)) and checked['sha256']==hash_file(out)
            assert pd.read_parquet(out,columns=['id']).id.to_list()==d.id.to_list()
            audit.extend(checked['audit'])
            outputs.append(out)
            continue
        with pysam.FastaFile(str(FA)) as fasta:
            text='NN'+fasta.fetch(chrom).upper()+'NN'
        b=np.unique(np.r_[d.start,d.end])
        ix=[np.searchsorted(b,d.start),np.searchsorted(b,d.end)]
        data={};qc=[]
        def add(label,sids,v):
            p,c,*tracks=v
            assert len(tracks)==len(sids) and len(p)>0
            y=sums(p,c,tracks,b,ix)
            qc.append(dict(chrom=chrom,kind=label,sids=','.join(sids),n=len(d),unrepeated_positions=len(p),bad=(c==16).sum(),
                            n_CAC=(c==1).sum(),n_CA=(c<4).sum()))
            for i,k in enumerate(KIND[:-1]):
                for j,sid in enumerate(sids):
                    data[f'{label}_{sid}_{k}_n']=np.rint(y[:,i,0]).astype('i4')
                    data[f'{label}_{sid}_{k}_m']=y[:,i,j+1]
        if source=='combined':
            seq=DEREF[np.frombuffer(text.encode(),np.uint8)]
            add('combined',['ctrl','mut'],combined(d,seq,text))
        elif source=='pilot':
            h=ANC/(chrom+'.h5')
            for method in METHODS:
                items=libraries(h,d,method,text)
                for sid,q in zip(SAMPLES,items,strict=True):add(method+'_all',[sid],q)
                add(method+'_common',SAMPLES,shared_arrays(items))
                # The first control and second mutant are absent from both H3K36 sample lists.
                add(method+'_independent',[SAMPLES[0],SAMPLES[3]],shared_arrays([items[0],items[3]]))
        else:raise ValueError(source)
        rec=pd.concat([d.reset_index(drop=True),pd.DataFrame(data)],axis=1)
        assert rec.id.is_unique and rec.notna().all().all()
        rec.to_parquet(out,compression='zstd',index=False)
        check=dict(script=hash_file(Path(__file__)),sha256=hash_file(out),audit=qc)
        meta.write_text(json.dumps(check,indent=2,default=int))
        outputs.append(out);audit.extend(qc)
    write(pd.DataFrame(audit),TAB/f'side_noncg_{source}_qc.tsv')
    print('complete',len(outputs),sum(p.stat().st_size for p in outputs),flush=True)

if __name__=='__main__':
    cmd=argparse.ArgumentParser()
    cmd.add_argument('source',choices=['combined','pilot'])
    execute(cmd.parse_args().source)
