# investigations/tet_reference/code/measure_pc.py
"""Matched positions. Both-strand and alternate control/split supports."""
from grid import *
from panels import U
import pyarrow as pa
pa.set_cpu_count(1)
pa.set_io_thread_count(1)
MET=['m','h']
STAGES=['p0','p7','wt','tk']
EV=['eC','eK','aC','aK']

def sections():
    g=read(O/'gene_regions.tsv.gz')
    g['id']=g.index
    g['window']='gene'
    e=read(O/'elements.tsv.gz')
    e['id']=e.index
    e['segment']='element'
    def ext(a,b,tag):
        return e.assign(start=e.center+a,end=e.center+b,window=tag)
    v=pd.concat([g,ext(-200,201,'core'),ext(-500,501,'inner'),ext(-2000,2001,'outer')],ignore_index=True)
    return v[['chrom','id','window','start','end','segment']]

def aggregate(pos,x,q,columns):
    assert len(pos)==len(x) and np.isfinite(x).all()
    n,s=rangesum(pos,x,q)
    length=np.searchsorted(pos,q.end)-np.searchsorted(pos,q.start)
    assert np.array_equal(length,n)
    n=n.astype(int)
    outer=q.window.eq('outer').to_numpy()
    inner=q.window.eq('inner').to_numpy()
    assert (q.id.to_numpy()[outer]==q.id.to_numpy()[inner]).all()
    n[outer]-=n[inner]
    s[outer]-=s[inner]
    val=np.divide(s*100,n[:,None],out=np.full_like(s,np.nan),where=(n[:,None]>0))
    a=q[['id','window']].reset_index(drop=True).copy()
    a.loc[outer,'window']='flank'
    b=pd.DataFrame(val,columns=columns).assign(n=n)
    return pd.concat([a,b],axis=1)[~inner].copy()

def get_grid(chrom):
    with np.load(K/f'{chrom}.npz') as f:
        p,raw=f['p'],f['raw']
    bad=raw[np.isfinite(raw)&(raw<0)]
    if len(bad)>0:assert bad.min()>-1e-12
    np.maximum(raw,0,out=raw)
    with np.load(C/f'{chrom}.npz') as f:
        assert np.array_equal(f['pos'],p)
        ev=f['rates']
        libs=read(R/'manifests/evoc_samples.tsv')
        assert np.array_equal(libs.sample_id,f['sample_id'])
        assert libs.condition.tolist()==(['control']*4+['mutant']*4)*2
        assert libs.stage.tolist()==['P12']*8+['adult']*8
    return p,raw,ev

def pcdata(chrom,q):
    pos,x,v=get_grid(chrom)
    ev_complete=(v[:,:,0]>=0).all(1)
    ss=np.isfinite(x[:,:,:,0]).all(2)
    rs=ss.any(1)&ev_complete
    p=pos[rs]
    y=np.where(ss[rs,:,None,None],x[rs],0.).sum(1)/ss[rs].sum(1)[:,None,None]
    assert np.isfinite(y).all()
    lab=v[rs].astype('f4')/1000
    cols=[s+'_'+m for s in STAGES for m in MET]
    libs=['lib'+str(i)+'_'+m for i in range(16) for m in MET]
    vals=np.column_stack([y.reshape(len(y),-1),lab.reshape(len(y),-1)])
    a=aggregate(p,vals,q,cols+libs)
    b=a.copy()
    for j,i in enumerate(EV):
        for m in MET:
            b[i+'_'+m]=a[[f'lib{k}_{m}' for k in range(j*4,j*4+4)]].mean(axis=1)
    b=b.drop(columns=libs)
    both=ss[rs].all(1)
    strict=aggregate(p[both],vals[both,:len(cols)],q,cols)
    broad=np.isfinite(x[:,:,1:,0]).all(2)
    present=broad.any(1)
    full=np.where(broad[:,:,None,None],x[:,:,1:],0.).sum(1)[present]/broad.sum(1)[present,None,None]
    pconly=aggregate(pos[present],full.reshape(len(full),-1),q,cols[2:])
    # Partition matched dyads before comparing maturation to genotype.
    flip=np.random.default_rng(7100+int(chrom[3:])).integers(0,2,len(p),dtype='i1')
    genes=q[q.window=='gene']
    splits=[aggregate(p[flip==k],vals[flip==k],genes,cols+libs).assign(fold=k) for k in [0,1]]
    print(chrom,len(pos),len(p),both.sum(),present.sum(),len(b),flush=True)
    return b,a,strict,pconly,pd.concat(splits)

if __name__=='__main__':
    q=sections()
    pages=[]
    for chrom in AUTO:
        pages.append(pcdata(chrom,q[q.chrom==chrom]))
    for data,name in zip(zip(*pages),['common','libraries','strict','pconly','split']):
        d=pd.concat(data,ignore_index=True)
        assert not d.duplicated(['id','window']+(['fold'] if name=='split' else [])).any()
        if name in ['libraries','split']:
            d.to_parquet(K/f'{name}.parquet',index=False)
        else:
            d.to_parquet(O/f'{name}.parquet',index=False)
