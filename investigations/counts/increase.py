# investigations/counts/increase.py
"""Does the association with H2AK119ub differ across measures on the same peak set?"""
from regional_check import *
from scipy.stats import t

SEED=971511
WEIGHTS=np.random.default_rng(SEED).multinomial(19,np.full(19,1/19),size=10000)


def draws(x,cond,mat):
    y=x.chrom.map({c:j for j,c in enumerate(AUTO)}).to_numpy()
    assert np.isfinite(y).all() and len(x)==len(mat) and cond.shape==(len(x),)
    d=np.bincount(y[cond],minlength=19)
    v=np.column_stack([np.bincount(y[cond],weights=z[cond],minlength=19) for z in mat.T])
    return np.vstack([v.sum(axis=0)/d.sum(),(WEIGHTS@v)/(WEIGHTS@d)[:,None]])


def estimate(u):
    h=np.quantile(u[1:],[.025,.975])
    return dict(value=u[0],lo=h[0],hi=h[1])


def main():
    x=read(OUTDIR/'adult_peaks_records.tsv.gz')
    m=read(OUTDIR/'adult_samples.tsv')
    ref=x.Annotation.eq('K119ub_Invariant').to_numpy()
    records=[]
    pairs=[]
    samples=[]
    masks=[]
    for design in ['sex','sex_batch']:
        tab=read(OUTDIR/f'peaks_{design}_models.tsv.gz').query("method=='edgeR'")
        frames={k:z.set_index('source_idx').loc[x.source_idx] for k,z in tab.groupby('mark') if k!='share'}
        # Reuse the same chromosome draw for every mark and both panels.
        for direction,sgn in [('K119ub_Up',1),('K119ub_Down',-1)]:
            target=x.Annotation.eq(direction).to_numpy()
            for sel,ok in [('all',np.ones(len(x),bool)),('clean',x.analysis.to_numpy())]:
                u=target&ok;v=ref&ok
                assert not np.any(u&v)
                base=dict(design=design,category=direction,subset=sel,n_target=u.sum(),n_ref=v.sum())
                for rule,thres in [('edgeR',None),('point',1.e-7),('one',1.),('five',5.)]:
                    if design=='sex' and rule!='edgeR':continue
                    tags=['mc','hmc','modc']
                    arr=[]
                    for mark in tags:
                        a=frames[mark]
                        value=((sgn*a.beta>0)&a.q.lt(.05)) if rule=='edgeR' else sgn*a.delta>thres
                        arr.append(value.to_numpy())
                    matrix=np.column_stack(arr)
                    A=draws(x,u,matrix);B=draws(x,v,matrix)
                    r=A-B
                    for j,k in [(2,0),(2,1),(0,1)]:
                        more=estimate((r[:,j]-r[:,k])*100)
                        z=dict(**base,rule=rule,first=tags[j],second=tags[k],target_first=matrix[u,j].sum(),
                             target_second=matrix[u,k].sum(),ref_first=matrix[v,j].sum(),ref_second=matrix[v,k].sum(),
                             first_difference=r[0,j]*100,second_difference=r[0,k]*100,**more)
                        for flag,idx in [('target',u),('ref',v)]:
                            z[flag+'_both']=(matrix[idx,j]&matrix[idx,k]).sum()
                            z[flag+'_first_only']=(matrix[idx,j]&~matrix[idx,k]).sum()
                            z[flag+'_second_only']=(~matrix[idx,j]&matrix[idx,k]).sum()
                        pairs.append(z)
                if design=='sex':continue
                n=x[m.sample_id+'_total_c'].to_numpy()
                fields={mark:x[m.sample_id+'_'+mark].to_numpy()/n*100 for mark in ['mc','hmc','modc']}
                fields['untyped']=fields['modc']-fields['mc']-fields['hmc']
                for mark,y in fields.items():
                    a,b=y[u].mean(axis=0),y[v].mean(axis=0)
                    for j,row in enumerate(m.itertuples()):
                        samples.append(dict(**base,mark=mark,sample=row.sample_id,gt=row.condition,batch=row.batch,
                                            sex=row.sex,target=a[j],ref=b[j],diff=a[j]-b[j]))
                    c=a-b
                    z=c[4:]-c[:4]
                    h=t.ppf(.975,3)*z.std(ddof=1)/2
                    effect=y[:,4:].mean(axis=1)-y[:,:4].mean(axis=1)
                    assert np.isclose(effect[u].mean()-effect[v].mean(),z.mean())
                    delta=draws(x,u,effect[:,None])-draws(x,v,effect[:,None])
                    records.append(dict(**base,mark=mark,target_mean=effect[u].mean(),target_median=np.median(effect[u]),
                          target_p10=np.quantile(effect[u],.1),target_p90=np.quantile(effect[u],.9),ref_mean=effect[v].mean(),
                          ref_median=np.median(effect[v]),ref_p10=np.quantile(effect[v],.1),ref_p90=np.quantile(effect[v],.9),
                          batch1=z[::2].mean(),batch2=z[1::2].mean(),min_pair=z.min(),max_pair=z.max(),
                          library_lo=z.mean()-h,library_hi=z.mean()+h,**estimate(delta[:,0])))
    for name,z in [('paired_risks',pairs),('peak_effects',records),('peak_pools',samples)]:
        d=pd.DataFrame(z)
        write(d,OUTDIR/(name+'.tsv'),float_format='%.10g')
        if name=='paired_risks':
            print(d.query("subset=='all' and design=='sex_batch' and first=='modc' and second=='mc'")[
             ['category','rule','first_difference','second_difference','value','lo','hi','target_both','target_first_only','target_second_only']].round(3).to_string(index=False))
        if name=='peak_effects':
            print(d.query("subset=='all'")[['mark','category','target_mean','target_median','ref_mean','ref_median',
                 'value','library_lo','library_hi','lo','hi']].round(3).to_string(index=False))


if __name__=='__main__':main()
