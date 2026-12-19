# investigations/polycomb/code/shipman_test.py
"""Characterize residual H3K36 ChIP profiles in an external target-depletion experiment."""
from shipman import *
from regions import genes
from anchors import GAPS
import pysam
import pyarrow as pa
pa.set_cpu_count(1)
pa.set_io_thread_count(1)
from scipy.stats import spearmanr

def bins():
    g=genes()
    q=[]
    with pysam.FastaFile(str(FA)) as fa:
        for c in AUTO:
            n=LENGTHS[c]//WIDTH
            seq=fa.fetch(c,0,n*WIDTH+1)
            a=np.frombuffer(seq.encode('ascii'),dtype='S1')
            raw=a[:n*WIDTH].reshape(n,WIDTH)
            both=(raw==b'C')|(raw==b'G')
            gc=np.mean(both,axis=1)
            v=np.mean(raw==b'N',axis=1)
            cpg=((a[:-1]==b'C')&(a[1:]==b'G')).reshape(n,WIDTH).sum(axis=1)
            s=WIDTH*np.arange(n)
            q.append(pd.DataFrame(dict(chrom=c,start=s,end=s+WIDTH,gc=gc,n_ratio=v,n_cpg=cpg)))
    j=pd.concat(q,ignore_index=True)
    j['masked']=overlap_mask(j,blacklists()['artifact'])|overlap_mask(j,bed(GAPS))|(j.n_ratio>0)
    j['genic']=overlap_mask(j,g)
    j['intergenic_far']=~overlap_mask(j.assign(start=j.start-10000,end=j.end+10000),g)
    j['coding']=overlap_mask(j,g[g.gene_type=='protein_coding'])
    j['island']=overlap_mask(j,read(OUT/'islands.tsv.gz'))
    assert len(j)==sum(LENGTHS[c]//WIDTH for c in AUTO)
    print('autosomal windows',len(j),'masked',j.masked.sum(),'intergenic alone',j.intergenic_far.sum())
    return j

def load_data():
    d=read(TAB/'shipman_sources.tsv')
    files=read(TAB/'shipman_all_tracks.tsv')
    t=d.merge(files,on=['gsm','url'],validate='one_to_one')
    assert len(t)==30
    print(t.groupby(['condition','mark'])[['tested','median','q99']].mean())
    y={}
    for row in t.itertuples():
        z=PUBLIC/(row.gsm+'.npz')
        assert hash_file(z)==row.saved_sha
        with np.load(z) as f:
            raw=np.concatenate([f[c] for c in AUTO])
            assert len(raw)==row.n and np.isfinite(raw).sum()==row.tested
            y[row.gsm]=raw
    x=bins()
    table=pd.concat([x,pd.DataFrame(y)],axis=1)
    cols=list(y)
    good=~table.masked&np.isfinite(table[cols].to_numpy()).all(axis=1)
    print('common valid',good.sum())
    table['valid']=good
    table.to_parquet(PUBLIC/'regions.parquet',compression='zstd',index=False)
    return table,t

def paired(x,weights):
    a,b=weights
    return (a@x)/(b@x)

def weight_extremes(frame,assign,control,method):
    high=assign>=np.quantile(assign,.9)
    low=assign<=np.quantile(assign,.1)
    if (high&low).any():raise ValueError('no assay support')
    x=frame.copy().reset_index(drop=True)
    if method=='unadjusted':
        a=high.astype(float);b=low.astype(float)
    else:
        x['gc_bin']=pd.qcut(x.gc,10,labels=False,duplicates='drop')
        x['cpg_bin']=pd.qcut(x.n_cpg,5,labels=False,duplicates='drop')
        x['other']=pd.qcut(control,5,labels=False,duplicates='drop')
        x['local']=x.start//2000000
        if method=='gc':keys=['chrom','gc_bin','cpg_bin','genic']
        elif method=='adjusted':keys=['chrom','gc_bin','cpg_bin','genic','other']
        elif method=='nearby':keys=['chrom','local','gc_bin','genic']
        else:raise ValueError(method)
        groups=x.groupby(keys).ngroup().to_numpy()
        h=np.bincount(groups,weights=high)[groups];l=np.bincount(groups,weights=low)[groups]
        p=h/np.maximum(h+l,1)
        a=high*(1-p);b=low*p
    assert min(a.sum(),b.sum())>=5
    a/=a.sum();b/=b.sum()
    if method!='unadjusted':
        assert np.max(abs(np.bincount(groups,weights=a-b)))<1e-7
    return a,b

def regions(name,x):
    if name=='intergenic':return x.intergenic_far
    if name=='all':return np.ones(len(x),bool)
    if name=='no_islands':return x.intergenic_far&~x.island
    raise ValueError(name)

def effects(core,weights,signal):
    a,b=weights
    ids=pd.factorize(core.chrom)[0]
    na=np.bincount(ids,weights=a)
    nb=np.bincount(ids,weights=b)
    assert max(na.max(),nb.max())<.70
    h=np.column_stack([np.bincount(ids,weights=a*v) for v in signal.T])
    l=np.column_stack([np.bincount(ids,weights=b*v) for v in signal.T])
    hi=h.sum(axis=0);lo=l.sum(axis=0)
    loo_high=(hi-h)/(1-na[:,None])
    loo_low=(lo-l)/(1-nb[:,None])
    assert np.isfinite(loo_high).all() and min(hi.min(),lo.min(),loo_high.min(),loo_low.min())>0
    coef=np.log2(hi/lo)
    omit=np.log2(loo_high/loo_low)
    return hi,lo,coef,omit

def summarize(v,deletes):
    k=len(v)
    g=len(deletes)
    n=deletes.mean(axis=1)
    estimate=v.mean()
    err=st.t.ppf(.975,g-1)*np.sqrt(((n-n.mean())**2).sum()*(g-1)/g)
    return dict(log_ratio=estimate,ratio=2**estimate,n_libraries=k,library_min=v.min(),library_max=v.max(),
                chrom_low=estimate-err,chrom_high=estimate+err,chrom_min=n.min(),chrom_max=n.max())

def test(table,meta):
    records=[];libs=[];summ=[];rho=[]
    frame=table[table.valid].reset_index(drop=True)
    for pop in ['intergenic','no_islands','all']:
        x=frame[regions(pop,frame)].reset_index(drop=True)
        for label in GROUPS:
            d=meta[meta.condition==label]
            targets={k:g.sort_values('rep').gsm.to_list() for k,g in d.groupby('mark')}
            values={k:x[cols].to_numpy(float) for k,cols in targets.items()}
            assert all(values[k].shape[1]==(3 if k in ['H3K36me3','H3K36me2'] else 2) for k in FULL)
            for mark in ['H3K36me3','H3K36me2']:
                for ref in ['H3K27me3','H3K9me3']:
                    for j,color in enumerate(targets[mark]):
                        r=spearmanr(values[mark][:,j],values[ref].mean(axis=1)).statistic
                        rho.append([pop,label,color,mark,ref,len(x),r])
            for index in ['H3K27me3','H3K9me3']:
                control='H3K9me3' if index=='H3K27me3' else 'H3K27me3'
                for i in [0,1]:
                    for mode in ['unadjusted','gc','adjusted','nearby']:
                        assignment=values[index][:,i]
                        a,b=weight_extremes(x,assignment,values[control].mean(axis=1),mode)
                        eq=dict(region=pop,condition=label,selector=index,rep=i+1,match=mode,n=len(x),
                            n_high=(a>0).sum(),n_low=(b>0).sum(),ess_high=1/(a@a),ess_low=1/(b@b),
                            gc_diff=(a-b)@x.gc,cpg_diff=(a-b)@x.n_cpg)
                        other=values[index][:,1-i]
                        eq['held_ratio']=(a@other)/(b@other)
                        effect={}
                        for target in ['H3K36me3','H3K36me2']:
                            cols=targets[target]
                            val=values[target]
                            high,low,z,leave=effects(x,(a,b),val)
                            effect[target]=z,leave
                            records.append({**eq,'target':target,**summarize(z,leave)})
                            for j,v in enumerate(z):
                                libs.append({**eq,'target':target,'gsm':cols[j],'upper':high[j],'lower':low[j],'log_ratio':v})
                            clipped=np.minimum(val,np.quantile(val,.995,axis=0))
                            _,_,w,l=effects(x,(a,b),clipped)
                            records.append({**eq,'target':target+'_cap995',**summarize(w,l)})
                        # A comparison across the two separately profiled depleted marks.
                        z,v=effect['H3K36me3'];y,u=effect['H3K36me2']
                        records.append({**eq,'target':'me3_minus_me2',**summarize(z-y,v-u)})
    q=pd.DataFrame(records)
    write(q,TAB/'shipman_effects.tsv.gz')
    write(pd.DataFrame(libs),TAB/'shipman_ip.tsv.gz')
    g=pd.DataFrame(rho,columns=['region','condition','library','target','reference','n','rho'])
    write(g,TAB/'shipman_correlations.tsv')
    print(q.query("region=='intergenic' and rep==1 and match=='adjusted' and not target.str.contains('cap')",engine='python')[['condition','selector','n','n_high','n_low','target','held_ratio','log_ratio','library_min','library_max','chrom_low','chrom_high']].round(4).to_string(index=False))
    print(g[g.region.eq('intergenic')].groupby(['condition','target','reference']).rho.agg(['min','mean','max']).round(4).to_string())
if __name__=='__main__':test(*load_data())
