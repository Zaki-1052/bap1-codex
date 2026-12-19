# investigations/polycomb/code/side_inference.py
"""Direct comparisons with neighboring intervals and chromosome-resampled sensitivity after side selection."""
from side_response import *
from itertools import product

def signals(method,d):
    if method=='plot':
        cols=ordered_tracks('P12')+ordered_tracks('adult')
        raw=grid.fetch_data(d,cols,REGIONS)
        assert all(valid.all() for valid,n,v in raw.values())
        yield 'plot',cols,{k:v for k,(_,_,v) in raw.items()},1.
    elif method=='raw':
        info=[];counts=[]
        for age in ('early','adult'):
            q=read(TAB/f'side_{age}_depth.tsv')
            assert q.condition.to_list()==['ctrl']*4+['mut']*4
            assert q.rep.to_list()==[1,2,3,4]*2
            info.append(q)
            y=read(TAB/f'side_{age}_counts.tsv.gz')
            assert d.landmark.equals(y.landmark)
            counts.append(y.set_index('landmark'))
        for mode in ['map30','unique','mono','short','long']:
            panels={}
            for k in REGIONS:
                for side in ['left','right']:
                    obs=[]
                    for q,y in zip(info,counts,strict=True):
                        v=y[[f'{mode}_{k}_{side}_{s}' for s in q.key]].to_numpy()
                        obs.append(v*1.e6/q[mode].to_numpy())
                    panels[k,side]=np.column_stack(obs)
            yield mode,info[0].key.to_list()+info[1].key.to_list(),panels,.25
    else:raise ValueError(method)

def resample(used,idx):
    labels,codes=np.unique(idx[used],return_inverse=True)
    groups=len(labels)
    if groups==5:
        pop=np.array(list(product(range(groups),repeat=groups)))
        draws=np.stack([(pop==i).sum(axis=1) for i in range(groups)],axis=1)
    else:
        rng=np.random.default_rng(720191)
        draws=rng.multinomial(groups,np.ones(groups)/groups,size=3000)
    def sums(x):
        tmp=np.zeros((groups,x.shape[1]))
        np.add.at(tmp,codes,x[used])
        return draws@tmp
    return sums

def measures(w,vals,r,pseudo,boot):
    first,second=w.T
    mat1=vals[r,'left'];mat2=vals[r,'right']
    a=first[:,None];b=second[:,None]
    upper=a*mat1+b*mat2
    lower=b*mat1+a*mat2
    logdiff=(a-b)*(np.log2(mat1+pseudo)-np.log2(mat2+pseudo))
    # Probability above the opposite side, ties count half.
    signed=.5*(a-b)*np.sign(mat1-mat2)
    h=upper.sum(axis=0);l=lower.sum(axis=0)
    assert min(h.min(),l.min())>0
    obs=dict(ratio=np.log2(h/l),meanlog=logdiff.sum(axis=0),probability=signed.sum(axis=0))
    bden=boot(a+b)
    q=dict(ratio=np.log2(boot(upper)/boot(lower)),meanlog=boot(logdiff)/bden,probability=boot(signed)/bden)
    return obs,q,h,l

def select(v,scope):
    # Use only the two untouched adult pairs for each baseline-matched comparison.
    early,adult=v[...,:8],v[...,8:]
    if scope=='baseline_A':adult=adult[...,[2,3,6,7]]
    if scope=='baseline_B':adult=adult[...,[0,1,4,5]]
    return [early,adult]

def intervals(z,scope):
    early,late=select(z,scope)
    out={}
    for k,v in [('early',early),('adult',late)]:
        c,m=np.split(v,2,axis=1)
        out[k]=(m-c).mean(axis=1)
    out['interaction']=out['adult']-out['early']
    assert all(np.isfinite(s).all() for s in out.values())
    ans={}
    for k,s in out.items():
        ans[k+'_chr_low'],ans[k+'_chr_high']=np.quantile(s,[.025,.975])
    return ans

def tests(w,ids,sig,pseudo,key,chrom):
    assert w.shape[1]==2 and w.min()>=0
    np.testing.assert_allclose(w.sum(axis=0),[.5,.5])
    region=key['region'];scope=key['scope']
    p=w.sum(axis=1)
    boot=resample(p>0,chrom)
    rows=[];sums=[];vals={};samples={}
    for r in REGIONS:
        vals[r],samples[r],hi,lo=measures(w,sig,r,pseudo,boot)
        for i,k in enumerate(ids):
            rows.append(dict(**key,where=r,sample=k,stage='P12' if i<8 else 'adult',condition='ctrl' if i%8<4 else 'mut',
                    rep=i%4+1,upper=hi[i],lower=lo[i],ratio=vals[r]['ratio'][i],meanlog=vals[r]['meanlog'][i],
                    probability=vals[r]['probability'][i]+.5))
    for other in REGIONS:
        if region==other:continue
        tag=region+'_minus_'+other
        vals[tag]={k:z-vals[other][k] for k,z in vals[region].items()}
        samples[tag]={k:z-samples[other][k] for k,z in samples[region].items()}
    for where,obs in vals.items():
        for kind,z in obs.items():
            age=compare_age(select(z,scope))
            qt=intervals(samples[where][kind],scope)
            sums.append(dict(**key,where=where,measure=kind,**age,**qt,ess=1/(p@p),n_loci=(p>0).sum()))
    return rows,sums

def execute(method):
    d=read(TAB/'side_measures.tsv.gz')[['landmark','chrom','center','held']]
    x=read(TAB/'side_weights.tsv.gz').assign(scope='complete')
    y=read(TAB/'side_refit_weights.tsv.gz')
    y=y[y.scope!='complete']
    w=pd.concat([x,y],ignore_index=True)
    cols=['driver','region','model','frac','scope']
    assert not w.duplicated(cols+['landmark']).any()
    output=[];profile=[]
    for mode,names,signals0,pseudo in signals(method,d):
        print(mode,flush=True)
        for key,z in w.groupby(cols):
            token=dict(zip(cols,key))
            a=z.set_index('landmark').reindex(d.landmark)[['left','right']].fillna(0.)
            rows,report=tests(a.to_numpy(),names,signals0,pseudo,dict(**token,mode=mode),d.chrom.to_numpy())
            output.extend(report);profile.extend(rows)
    u=pd.DataFrame(output)
    if method=='plot':
        check=read(TAB/'side_effects.tsv')
        merge=check.merge(u[u.scope.eq('complete')],on=['driver','region','model','frac','where','measure'],validate='1:1')
        assert len(merge)==len(check)
        for k in ('early','adult','interaction','low','high'):
            np.testing.assert_allclose(merge[k+'_x'],merge[k+'_y'],atol=1e-7)
        print('All original mean-log and log-ratio comparisons agree.',flush=True)
    write(u,TAB/f'side_{method}_inference.tsv.gz')
    write(pd.DataFrame(profile),TAB/f'side_{method}_samples.tsv.gz')
    restricted=u.query("mode in ['plot','map30'] and measure=='ratio' and where==region and driver=='k36me2' and model=='local' and frac==.25")
    print(restricted[['region','scope','early','adult','interaction','low','high','adult_chr_low','adult_chr_high','interaction_chr_low','interaction_chr_high']].round(3).to_string(index=False))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('method',choices=['raw','plot'])
    execute(p.parse_args().method)
