# investigations/polycomb/code/me1_sides.py
"""Read out H3K27me1, H3K27ac or H2AK119ub at the prefit K36-selected sides and centers."""
from coding_counts import roster,METHODS,TAB
from coding_contrasts import sample_design
from side_evidence import *
from side_inference import measures,resample,REGIONS
import side_counts as sc
import fragment_quant as fq
import argparse,json

SELECT=['complete','within_gene','nonoverlap','extended','b1','b2','full','raw']

def count(label):
    x=read(TAB/'side_measures.tsv.gz')[['landmark','chrom','center','held']]
    assert x.landmark.is_unique and len(x)==4437
    s=roster(label)
    data={};depth=[]
    for r in s.itertuples():
        v,m,k=sc.one(x,r)
        depth.append(dict(key=r.key,checks=k,**m))
        for (method,where,side),values in v.items():
            data[f'{method}_{where}_{side}_{r.key}']=values
    write(pd.concat([x,pd.DataFrame(data)],axis=1),TAB/f'side_{label}_counts.tsv.gz')
    d=s.merge(pd.DataFrame(depth),on='key',validate='1:1')
    assert d.key.equals(s.key)
    write(d,TAB/f'side_{label}_depth.tsv')
    print(d[['key','condition','age','map30','unique','checks']].to_string(index=False))

def raw_centers(d,s,mode):
    values=[];library=[]
    for r in s.itertuples():
        file=fq.DEST/(r.key+'.parquet')
        meta=json.loads((fq.DEST/(r.key+'.json')).read_text())
        assert hash_file(file)==meta['sha256'] and meta['source']==r.sha256
        v=pd.read_parquet(file,columns=['landmark',mode+'_local'],use_threads=False).set_index('landmark').loc[d.landmark]
        values.append(v.iloc[:,0].to_numpy())
        library.append(meta[mode])
    return np.column_stack(values),np.asarray(library)

def groups(d):
    u=read(TAB/'timing_weights.tsv.gz')
    for name in ['base','RNA','balance_A','balance_B','balance_all']:
        x=u[u.population.eq('primary')&u.rule.eq(name)].set_index('landmark').loc[d.landmark]
        yield 'timing_'+name,x.upper.to_numpy(),x.lower.to_numpy()
    x=read(TAB/'joint_weights_all.tsv.gz')
    x=x[x.test.eq('combined')&x['mode'].eq('loc')].set_index('landmark')
    assert x.index.isin(d.landmark).all()
    v=x.reindex(d.landmark).fillna(0)
    yield 'joint_loc',v.w_high.to_numpy(),v.w_low.to_numpy()
    flag=d.relative_new.to_numpy()
    yield 'new',flag/flag.sum(),(~flag)/(~flag).sum()

def readouts(label):
    d=read(TAB/'joint_sites_all.tsv.gz')
    y=read(TAB/f'side_{label}_counts.tsv.gz')
    s=read(TAB/f'side_{label}_depth.tsv')
    assert roster(label).key.equals(s.key)
    assert y.landmark.isin(d.landmark).all()
    fit=sample_design(s)
    stats=[];lib=[]
    w=fixed_weights(extra=True)
    def store(group,mode,area,summary,v,boot,high,low,info):
        key=dict(assay=label,group=group,mode=mode,area=area,summary=summary)
        assert np.isfinite(boot).all()
        attrs=fit(v,boot)
        if label!='normal':
            for j,q in enumerate(sorted(set(s.collection)),1):
                use=s.collection.eq(q)
                z=v[use.to_numpy()]
                a,b=np.split(z,2)
                attrs[f'collection_{j}']=b.mean()-a.mean()
        stats.append(dict(**key,**info,**attrs))
        for i,r in s.iterrows():
            lib.append(dict(**key,key=r.key,age=r.age,condition=r.condition,rep=r.rep,
                            high=high[i],low=low[i],contrast=v[i]))
    for mode in ['map30','unique','mono','short','long']:
        vals,n=raw_centers(d,s,mode)
        np.testing.assert_array_equal(n,s[mode])
        rate=vals*1e6/n[None,:]
        fn=chromosome_draws(d.chrom.to_numpy())
        for group,a,b in groups(d):
            h=a@rate;l=b@rate
            info=dict(n_eligible=len(d),n_upper=(a>0).sum(),n_lower=(b>0).sum(),
                      ess=1/np.sum(((a+b)/2)**2))
            for stat in ['ratio','meanlog']:
                v,boot=population_contrast(rate,a,b,fn,stat,pseudo=.25)
                store(group,mode,'center',stat,v,boot,h,l,info)
        counts={}
        for k in REGIONS:
            for side in ['left','right']:
                keys=[f'{mode}_{k}_{side}_{q}' for q in s.key]
                counts[k,side]=y[keys].to_numpy()*1.e6/n[None,:]
        for (group,region),weight in w.items():
            if group not in SELECT:continue
            assert weight.index.isin(y.landmark).all()
            z=weight.reindex(y.landmark).fillna(0.).to_numpy()
            keep=z.sum(axis=1)>0
            draw=resample(keep,y.chrom.to_numpy())
            q,boot,h,l=measures(z,counts,region,.25,draw)
            info=dict(n_eligible=len(weight),n_upper=keep.sum(),n_lower=keep.sum(),ess=1/np.sum(z.sum(axis=1)**2))
            for k in ['ratio','meanlog','probability']:
                store(group,mode,region,k,q[k],boot[k],h,l,info)
    reports=pd.DataFrame(stats)
    write(reports,TAB/f'side_{label}_fixed.tsv.gz')
    write(pd.DataFrame(lib),TAB/f'side_{label}_fixed_libraries.tsv.gz')
    t=reports[reports['mode'].eq('map30')&reports.summary.eq('ratio')&
              reports.group.isin(['timing_base','timing_balance_all','joint_loc','new','complete','within_gene','full'])]
    print(t[['group','area','estimate','low','high','chr_low','chr_high','first','second']].round(3).to_string(index=False))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('label',choices=['me1','normal','ac','ub'])
    p.add_argument('action',choices=['count','read'])
    x=p.parse_args()
    if x.action=='count':count(x.label)
    else:readouts(x.label)
