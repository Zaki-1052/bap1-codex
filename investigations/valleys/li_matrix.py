# investigations/valleys/li_matrix.py
"""Join published cortical CGs from Li et al. to Bap1 and Gu on identical genomic positions."""
from reference import *
from time import monotonic
import json
sys.path.insert(0,str(R/'investigations/ring_dna'))
from joint import load_grid,grid_summary,GU,REGIONS,BIO
from li_sources import LATE,DAY0


def public(mode):
    t=read(OTHER/'li_methylc_sources.tsv')
    t=t[t.published]
    if mode=='P39':t=t[t.title.str.contains('P39')]
    ids=LATE+([] if mode=='P39' else DAY0)
    assert list(t.gsm)==[f'GSM{i}' for i in ids]
    assert t.title.str.contains('Control').tolist()==[True]*2+[False]*2+([] if mode=='P39' else [True]*6+[False]*2)
    records=[]
    for row in t.itertuples():
        f=RING/'li'/f'{row.gsm}.npz'
        info=json.loads(f.with_suffix('.json').read_text())
        assert info['gsm']==row.gsm and info['sha256']==hash_file(f)
        assert info['allc']==row.url and info['source_bytes']==row.size and row.title==info['sample']
        records.append({k:v for k,v in info.items() if k!='chromosomes'})
    return pd.DataFrame(records)


def get_li(ids,c,pos):
    full=np.load(C/f'{c}.npz')['pos']
    j=np.searchsorted(full,pos)
    np.testing.assert_array_equal(full[j],pos)
    cols=[]
    for s in ids:
        with np.load(RING/'li'/(s+'.npz')) as f:v=f[c]
        assert v.shape==(len(full),2)
        cols.append(v[j])
    d=np.stack(cols,axis=1)
    m=d[:,:,0].astype('f8')
    n=d[:,:,1].astype('f8')
    a=np.divide(100*m,n,where=n>0,out=np.full_like(m,np.nan))
    return a,n


def groups(mode,g,li,n):
    late=n[:,:4].min(1)>=5
    common=g.min(1)>=0
    if mode=='P39':
        yield 'P39',late,li
        yield 'P39Gu',late&common,np.column_stack([li,g/10.])
    else:
        young=n[:,4:].min(1)>=2
        yield 'both',late&young,li
        yield 'bothGu',late&young&common,np.column_stack([li,g/10.])


def collect(mode):
    t=public(mode)
    x=read(OTHER/'anchors.tsv.gz')
    rows=[];output={};counts={};samples={}
    for c in AUTO:
        tic=monotonic()
        pos,lab,g=load_grid(c)
        Li,n=get_li(t.gsm,c,pos)
        j=np.flatnonzero(x.chrom.eq(c))
        q=x.center.to_numpy()[j].astype('i8')
        for name,sel,ext in groups(mode,g,Li,n):
            mat=np.column_stack([lab[sel,2::3],ext[sel]])
            labels=BIO.sample_id.tolist()+list(t.gsm)+(GU if name.endswith('Gu') else [])
            assert len(labels)==mat.shape[1]
            assert np.isfinite(mat).all() and mat.min()>=0 and mat.max()<=100.00001
            k,v=grid_summary(pos[sel],mat,q)
            rows.append(dict(mode=name,chrom=c,sites=int(sel.sum()),full_lab=len(pos),
                             centers=int((k[:,0]>0).sum()),near=int((k[:,1]>0).sum()),
                             flank=int((k[:,2]>0).sum()),paired=int(((k[:,0]>0)&(k[:,2]>0)).sum())))
            if name not in output:
                output[name]=np.full((len(x),len(REGIONS),len(labels)),np.nan,dtype='f4')
                counts[name]=np.full((len(x),len(REGIONS)),-1,dtype='i4')
                samples[name]=labels
            assert samples[name]==labels
            output[name][j]=v
            counts[name][j]=k
        print(c,rows[-2]['sites'],rows[-1]['sites'],'seconds',round(monotonic()-tic,1),flush=True)
    records=[]
    for k,a in output.items():
        f=KEEP/(k+'_joint.npz')
        n=counts[k]
        assert np.min(n)>=0 and (np.isfinite(a).all(axis=2)==(n>0)).all()
        np.savez_compressed(f,observations=a,n=n,samples=samples[k],rows=x.row,centers=x.center)
        records.append(dict(key=k,file=f.name,sha256=hash_file(f),size=f.stat().st_size,library_count=a.shape[2]))
    write(t,TAB/f'li_{mode}_sources.tsv')
    write(pd.DataFrame(records),TAB/f'li_{mode}_manifest.tsv')
    z=pd.DataFrame(rows)
    write(z,TAB/f'li_{mode}_grid.tsv')
    print(z.groupby('mode').sum(numeric_only=True))


def dataset(k,x):
    version='P39' if k.startswith('P39') else 'all'
    m=read(TAB/f'li_{version}_manifest.tsv').set_index('key').loc[k]
    f=KEEP/m.file
    assert hash_file(f)==m.sha256
    metadata=read(TAB/f'li_{version}_sources.tsv')
    with np.load(f) as z:
        np.testing.assert_array_equal(x.row,z['rows'])
        np.testing.assert_array_equal(x.center,z['centers'])
        samples=z['samples'].tolist()
        assert samples==BIO.sample_id.tolist()+list(metadata.gsm)+(GU if k.endswith('Gu') else [])
        v=z['observations'].astype(float)
        n=z['n']
    return samples,n,v


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('mode',choices=['P39','all'])
    collect(p.parse_args().mode)
