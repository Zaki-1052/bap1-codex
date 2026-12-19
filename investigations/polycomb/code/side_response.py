# investigations/polycomb/code/side_response.py
"""Within a summit compare the two flanks selected by an independent normal or H3K36me2 measurement."""
from regional_measures import *
from age_interaction import estimate as compare_age, ordered_tracks
from k36_six import pairs
from raw_stats import ci

REGIONS=['inner','near','outer']
K36_ALL=[f'adult_k36me2_{s}_main_{r}' for s in ('ctrl','mut') for r in range(1,7)]
BASE=['ub_c','ub_d','ac_c','ac_d','atac_c','gc','cg']
ADJUST=['e_ac_c','e_ub_c','e_ac_d','e_ub_d','e_me3_c','P21mP7_input']

def prepare(x):
    # Enroll identical complete left and right tile sets for comparisons across distances.
    obs=grid.fetch_data(x,grid.LAB,REGIONS)
    use=np.ones(len(x),dtype=bool)
    for (k,s),(valid,n,v) in obs.items():
        lo,hi=grid.MAP[k]
        use &= valid&(n==hi-lo+1)
    d=x[use].reset_index(drop=True)
    print('complete paired loci',len(d),'of',len(x),flush=True)
    assert len(d)>.90*len(x)
    data={k:v[2][use] for k,v in obs.items()}
    chroms=d.groupby('chrom').indices
    # The main grid omits the K36 sensitivity pair. Read all six directly and verify the overlapping five.
    k36={r:np.empty((len(d),2,12)) for r in REGIONS}
    seqlinks={r:np.empty((len(d),2,2)) for r in REGIONS}
    with pysam.FastaFile(str(FA)) as fasta:
        for c,ii in chroms.items():
            loc=d.center.to_numpy()[ii]//1000
            raw=pd.read_parquet(grid.BASE/'tiles'/f'{c}.parquet',columns=['start',*K36_ALL],use_threads=False)
            assert np.array_equal(raw.start,np.arange(len(raw))*1000)
            v=raw[K36_ALL].to_numpy(dtype='f8')
            prefix=np.vstack([np.zeros(v.shape[1]),np.cumsum(v,axis=0)])
            for r in REGIONS:
                for j,s in enumerate(['left','right']):
                    low,high=grid.positions(r,s)
                    a=loc+low;b=loc+high
                    assert a.min()>=0 and b.max()<=len(raw)
                    k36[r][ii,j]=(prefix[b]-prefix[a])/(high-low)
                    for row,start,end in zip(ii,a,b,strict=True):
                        seq=fasta.fetch(c,int(start*1000),int(end*1000))
                        assert len(seq)==(high-low)*1000 and 'N' not in seq
                        seqlinks[r][row,j]=[(seq.count('C')+seq.count('G'))/len(seq),seq.count('CG')/len(seq)]
    for r in REGIONS:
        for k,col in enumerate(K36_ALL):
            if col not in grid.LAB:continue
            for j,s in enumerate(['left','right']):
                np.testing.assert_allclose(k36[r][:,j,k],data[r,s][:,grid.LAB.index(col)],rtol=1e-5,atol=1e-6)
        d[f'{r}_side_gc']=seqlinks[r][:,1,0]-seqlinks[r][:,0,0]
        d[f'{r}_side_cg']=seqlinks[r][:,1,1]-seqlinks[r][:,0,1]
    return d,data,k36

def split_di(z):
    v=np.log2(1+z.reshape(len(z),2,2,6))
    m=v[:,1]-v[:,0]
    for step,(s,b,t) in enumerate(pairs('balanced')):
        choose=(m[:,1,s]-m[:,0,s]).mean(axis=1)
        base=m[:,0,b].mean(axis=1)
        check=(m[:,1,t]-m[:,0,t]).mean(axis=1)
        yield step,choose,base,check

def split_external(d,r,k):
    for i,(s,t) in enumerate([('A','B'),('B','A')]):
        select=d[f'{r}_side_{k}_{s}'].to_numpy()
        check=d[f'{r}_side_{k}_{t}'].to_numpy()
        yield i,select,None,check

def assign(d,r,driver,splits,model,frac=.25,extra=(),terms=None):
    # Balance sites where the nominated side is right versus left. This makes the
    # signed side difference of each included covariate zero after averaging.
    result=[];audit=[]
    for j,score,base,verify in splits:
        assert np.isfinite(score+verify).all()
        cut=np.quantile(abs(score),1-frac)
        use=(abs(score)>=cut)&(score!=0)
        marker=score[use]>0
        parts=BASE.copy() if terms is None else list(terms)
        if model=='unadjusted':parts=[]
        if model=='extended':parts+=ADJUST
        parts+=list(extra)
        cov=pd.DataFrame({name:d[f'{r}_side_{name}'].to_numpy()[use] for name in parts},index=np.arange(use.sum()))
        if model!='unadjusted' and base is not None:cov['K36control']=base[use]
        key=dict(driver=driver,region=r,model=model,frac=frac,split=j,n_sites=len(d),used=use.sum(),right=marker.sum(),cut=cut)
        try:
            with warnings.catch_warnings():
                warnings.simplefilter('error',PerfectSeparationWarning)
                h,l,test=weigh(marker,cov)
        except (PerfectSeparationWarning,BalanceFailure) as e:
            audit.append(dict(**key,supported=False,reason=str(e)))
            continue
        a=np.zeros((len(d),2))
        # Column 0 is a high left side, 1 a high right side. Contribution to each site sums to its weight.
        a[use]=np.column_stack([l,h])*.5
        signed=a[:,1]-a[:,0]
        result.append(a)
        audit.append(dict(**key,supported=True,ess_left=1/(l@l),ess_right=1/(h@h),
             max_abs_smd=test.weighted_smd.abs().max() if len(test) else 0.,
             score=signed@score,holdout=signed@verify,
             ub=signed@d[f'{r}_side_ub_d'],ac=signed@d[f'{r}_side_ac_d'],gc=signed@d[f'{r}_side_gc'],
             early=signed@d[f'{r}_side_e_me3_d'],adult=signed@d[f'{r}_side_me3_d']))
    if not result:return None,audit
    avg=np.mean(result,axis=0)
    np.testing.assert_allclose(avg.sum(axis=0),[.5,.5])
    return avg,audit

def actual(w,left,right,pseudo):
    a,b=w.T
    upper=a@left+b@right;lower=b@left+a@right
    assert min(upper.min(),lower.min())>0
    ratio=np.log2(upper/lower)
    meanlog=(a-b)@(np.log2(pseudo+left)-np.log2(pseudo+right))
    return upper,lower,ratio,meanlog

def calc(d,signals,exposure,w):
    results=[];lib=[]
    for r in REGIONS:
        left=signals[r,'left'];right=signals[r,'right']
        by_age={'ratio':[],'meanlog':[]}
        for age in ['P12','adult']:
            names=ordered_tracks(age)
            cols=[grid.LAB.index(k) for k in names]
            high,low,ratio,m=actual(w,left[:,cols],right[:,cols],1.)
            for label,v in [('ratio',ratio),('meanlog',m)]:
                by_age[label].append(v)
                lib.extend([{**exposure,'measure':label,'where':r,'age':age,'track':k,'upper':u,'lower':l,'readout':z}
                      for k,u,l,z in zip(names,high,low,v,strict=True)])
        for label,p in by_age.items():
            results.append(dict(**exposure,where=r,measure=label,**compare_age(p)))
    return results,lib

def run():
    x=matched('primary')
    d,raw,k36=prepare(x)
    audit=[];effects=[];libs=[];weights=[]
    for r in REGIONS:
        for driver in ['k36me2','P21','P7','P21mP7','P21mP7_IP','P21mP7_input']:
            modes=['unadjusted','local','extended'] if driver=='k36me2' else ['unadjusted','local']
            for model in modes:
                for fraction in ([.25,1.] if driver=='k36me2' else [.25]):
                    key=dict(driver=driver,region=r,model=model,frac=fraction)
                    groups=split_di(k36[r]) if driver=='k36me2' else split_external(d,r,driver)
                    w,rows=assign(d,r,driver,groups,model,fraction)
                    audit.extend(rows)
                    if w is None:continue
                    out,track=calc(d,raw,key,w)
                    effects.extend(out);libs.extend(track)
                    weights.append(pd.DataFrame(dict(**key,landmark=d.landmark,left=w[:,0],right=w[:,1])))
    df=pd.DataFrame(effects)
    write(df,TAB/'side_effects.tsv')
    write(pd.DataFrame(libs),TAB/'side_libraries.tsv.gz')
    write(pd.DataFrame(audit),TAB/'side_support.tsv.gz')
    write(pd.concat(weights,ignore_index=True),TAB/'side_weights.tsv.gz')
    cols=['landmark','chrom','center','held']+[f'{r}_side_{k}' for r in REGIONS for k in set(BASE+ADJUST+['P7','P21','P21mP7','me3_d','e_me3_d'])]
    write(d[sorted(cols)],TAB/'side_measures.tsv.gz')
    print(df.query("measure=='ratio' and frac==.25 and model=='local' and where==region")[['driver','region','early','adult','adult_low','adult_high','interaction','low','high']].round(3).to_string(index=False))
    print(df.query("measure=='ratio' and frac==.25 and model=='local'").pivot(index=['driver','region'],columns='where',values='adult').round(3))
if __name__=='__main__':run()
