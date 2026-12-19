# investigations/polycomb/code/regional_grid.py
"""Recover matched 1 kb subregions on both sides of eligible adult H2AK119ub summits."""
from anchors import *
from measure import BASE
import json

FOLDER=RET/'regional'
PUBLIC=RET/'matlik'
MAP={'zero':(0,0),'center':(-2,2),'inner':(1,2),'near':(3,10),'outer':(11,50),'distant':(51,100),'far':(101,200)}
MARKS_USED={'adult':['me3','k36me2','ac','ub','ring','atac'],'P12':['me3','ac','ub']}
LAB=[col for age,marks in MARKS_USED.items() for mark in marks for gt in ('ctrl','mut') for col in tracknames(mark,gt,age)]
PAIRS=read(TAB/'matlik_pairs.tsv')
STAGES=['P7','P12','P21']
LAAS=read(TAB/'laas_tracks.tsv')

def harmonic():
    return pd.concat([PAIRS.assign(mark='H3K27me3'),pd.DataFrame([dict(ip=r.gsm,
              input_gsm=LAAS[(LAAS.age==r.age)&(LAAS.mark==r.mark)&LAAS.role.eq('input')].gsm.item(),
              stage=r.age,rep=1,mark=r.mark) for r in LAAS[LAAS.role.eq('IP')].itertuples()])],ignore_index=True)

def coords():
    d=read_panel(use='all')
    d=d.loc[d.direction.eq('gain')|d.epi_ac,['landmark','chrom','center','held','direction','epi_ac','epi_me3']].copy()
    d=d.reset_index(drop=True)
    assert len(d)==16381+3560+535 and d.landmark.is_unique
    d['tile']=d.center//1000
    return d

def positions(name,side):
    low,high=MAP[name]
    if side=='left':return -high,-low+1
    if side=='right':return low,high+1
    if side=='both' and name in ['zero','center']:return low,high+1
    raise ValueError((name,side))

def extract(x):
    # The public measurements already use 1 kb bins, mm10.
    metadata=pd.concat([read(TAB/'matlik_tracks.tsv'),LAAS],ignore_index=True)
    assert len(metadata)==41 and metadata.gsm.is_unique
    names=metadata.gsm.to_list()
    files={}
    for r in metadata.itertuples():
        file=PUBLIC/f'{r.gsm}.npz'
        assert hash_file(file)==r.product_sha
        files[r.gsm]=np.load(file)
    log=[];check=[]
    medians=[]
    FOLDER.mkdir(exist_ok=True)
    for chrom,idx in x.groupby('chrom').indices.items():
        print('chromosome',chrom,len(idx),flush=True)
        panel=x.iloc[idx].reset_index(drop=True)
        d=pd.read_parquet(BASE/'tiles'/f'{chrom}.parquet',columns=[*COLUMNS,*LAB],use_threads=False)
        u=np.arange(len(d))*1000
        assert d.chrom.eq(chrom).all() and np.array_equal(d.start,u) and len(d)==(LENGTHS[chrom]+999)//1000
        source=np.column_stack([f[chrom] for f in files.values()])
        assert len(source)==len(d) and source.shape[1]==len(names)
        keep=(clean(d[COLUMNS]).clean&~overlap_mask(d,bed(GAPS))&(d.end-d.start==1000)).to_numpy()
        flat=np.column_stack([source,d[LAB].to_numpy()])
        assert np.isfinite(flat).all() and flat.min()>=0
        n=len(keep)//5*5
        ref=keep[:n].reshape(-1,5).all(axis=1)
        raw=source[:n].reshape(-1,5,len(names)).mean(axis=1,dtype='f8')[ref]
        med=np.median(raw,axis=0)
        assert med.min()>0
        medians.extend([dict(chrom=chrom,gsm=k,median=m,n_bins=len(raw)) for k,m in zip(names,med,strict=True)])
        selector=panel.tile.to_numpy()
        mat=np.column_stack([keep,flat*keep[:,None]])
        prefix=np.vstack([np.zeros(mat.shape[1]),mat.cumsum(axis=0,dtype='f8')])
        parts=[]
        for key in MAP:
            sides=['both'] if key in ('zero','center') else ['left','right']
            for where in sides:
                a,b=positions(key,where)
                lo=(selector+a).clip(0,len(d));hi=(selector+b).clip(0,len(d))
                w=prefix[hi]-prefix[lo]
                for i in np.linspace(0,len(lo)-1,min(len(lo),7),dtype=int):
                    np.testing.assert_allclose(mat[lo[i]:hi[i]].sum(axis=0,dtype='f8'),w[i],rtol=1e-5,atol=1e-5)
                nt=w[:,0]
                valid=nt>=(b-a)*(.7 if b-a>=8 else 1.)
                avg=w[:,1:]/np.maximum(nt[:,None],1)
                assert np.min(avg)>-1e-6
                # Omit incomplete central or side windows in downstream summaries.
                rec=pd.DataFrame(avg.astype('f4'),columns=names+LAB)
                rec.insert(0,'valid',valid)
                rec.insert(0,'tiles',nt.astype(int))
                rec.insert(0,'side',where)
                rec.insert(0,'range',key)
                rec.insert(0,'row',idx)
                parts.append(rec)
                check.append(dict(chrom=chrom,where=where,region=key,n=len(valid),valid=valid.sum(),windows=b-a))
        out=pd.concat(parts,ignore_index=True)
        path=FOLDER/(chrom+'.parquet')
        out.to_parquet(path,index=False,compression='zstd')
        log.append(dict(chrom=chrom,path=path,rows=len(out),bytes=path.stat().st_size,sha256=hash_file(path)))
    for f in files.values():f.close()
    write(pd.DataFrame(medians),TAB/'regional_reference.tsv')
    write(pd.DataFrame(check),TAB/'regional_grid_coverage.tsv')
    write(pd.DataFrame(log),TAB/'regional_grid_files.tsv')
    write(x,TAB/'regional_grid.tsv.gz')

def fetch_data(d,columns,regions):
    base=read(TAB/'regional_grid.tsv.gz')
    assert d.landmark.is_unique and d.landmark.isin(base.landmark).all()
    lookup=base.reset_index().set_index('landmark').loc[d.landmark]
    np.testing.assert_array_equal(d.center,lookup.center)
    np.testing.assert_array_equal(d.chrom,lookup.chrom)
    use=lookup['index'].to_numpy()
    cols=['row','range','side','tiles','valid',*columns]
    assert len(cols)==len(set(cols))
    tables=[pd.read_parquet(FOLDER/f'{c}.parquet',columns=cols,filters=[('range','in',regions)],use_threads=False)
            for c in d.chrom.unique()]
    y=pd.concat(tables,ignore_index=True)
    answer={}
    for (region,side),g in y.groupby(['range','side']):
        x=g.set_index('row',verify_integrity=True).loc[use]
        assert x.notna().all().all()
        answer[region,side]=(x.valid.to_numpy(),x.tiles.to_numpy(),x[columns].to_numpy(dtype='f8'))
    assert set(k for k,s in answer)==set(regions)
    return answer

def pooled(a,region,side='both'):
    if (region,side) in a:return a[region,side][0],a[region,side][2]
    if side!='both':raise KeyError((region,side))
    lv,ln,l=a[region,'left'];rv,rn,r=a[region,'right']
    return lv&rv,(l*ln[:,None]+r*rn[:,None])/np.maximum((ln+rn)[:,None],1)

def verify(x):
    chk=read(TAB/'regional_reference.tsv').pivot(index='chrom',columns='gsm',values='median')
    old=read(TAB/'matlik_reference.tsv')
    for r in old.itertuples():
        np.testing.assert_allclose([r.med_ip,r.med_input],[chk.loc[r.chrom,r.ip],chk.loc[r.chrom,r.input_gsm]],rtol=1e-6)
    prev=pd.read_parquet(RET/'external_me3.parquet',use_threads=False).set_index('landmark').loc[x.landmark]
    ids=pd.unique(PAIRS[['ip','input_gsm']].to_numpy().ravel()).tolist()
    aux=fetch_data(x,ids,['center','outer'])
    for zone,label in [('center','L'),('outer','flank')]:
        valid,values=pooled(aux,zone)
        assert np.array_equal(valid,prev['clean5' if zone=='center' else 'cleanF'])
        v=np.log2(values/chk.loc[x.chrom,ids].to_numpy()+.1)
        for r in PAIRS.itertuples():
            q=v[:,ids.index(r.ip)]-v[:,ids.index(r.input_gsm)]
            np.testing.assert_allclose(q[valid],prev[f'{r.stage}_{r.rep}_{label}'].to_numpy()[valid],rtol=1e-4,atol=1e-5)
    print('Historical independent GC reference, central and flanking means verified')
    from neighborhood import read_ring
    reg=read_ring(use='all',fields=LAB).loc[x.landmark]
    grids=fetch_data(x,LAB,['outer'])
    valid,raw=pooled(grids,'outer')
    np.testing.assert_array_equal(valid,reg.adequate)
    np.testing.assert_allclose(raw[valid],reg[LAB].to_numpy()[valid],rtol=1e-4,atol=1e-5)
    print('Lab individual track means verified against the earlier 11-50 kb tables')

if __name__=='__main__':
    x=coords()
    extract(x)
    verify(x)
