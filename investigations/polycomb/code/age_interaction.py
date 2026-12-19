# investigations/polycomb/code/age_interaction.py
"""Measure how the within-library high/low H3K36me2 contrast changes from P12 to adults."""
from age_scores import *
import fragment_quant as fq
from raw_stats import ci

def ordered_tracks(stage):
    names=[k for gt in ('ctrl','mut') for k in tracknames('me3',gt,stage)]
    if stage=='adult':
        # Plot order 2,1,3,4 corresponds to public age order P68,P50,P61,P61.
        best=read(TAB/'plot_best.tsv').query("mark=='me3'").sort_values(['condition','sheet_rep'])
        assert best.genotype_matches.all() and best.reciprocal.all()
        expected=[names[i] for i in [1,0,2,3,5,4,6,7]]
        assert expected==best['plot'].to_list()
        return expected
    check=read(TAB/'fragment_identity_early.tsv').sort_values('rho',ascending=False).drop_duplicates('key')
    check=check.sort_values('key')
    assert check.rho.min()>.9 and check.track.to_list()==names
    return names

def from_plots(d):
    lab={};sign={};valid={}
    for age in ['P12','adult']:
        names=ordered_tracks(age)
        panels={}
        for area in ['body','local','near','core']:
            q=fetch('ub',area,columns=['row',*names]).set_index('row').loc[d.row]
            panels[area]=q[names].to_numpy(float)
        y=read_ring(use='all',fields=names).loc[d.landmark]
        panels['outer']=y[names].to_numpy(float)
        valid[age]=y.adequate.to_numpy()
        sign[age]=names
        lab[age]=panels
    use=valid['P12'] & valid['adult']
    yield 'plot',lab,sign,use,1.

def from_counts(d):
    for mode in fq.PRIMARY:
        lab={};names={};both=[]
        for age,source in [('P12','early'),('adult','adult')]:
            panels={}
            key=None
            for area in ['local','body','core','near','flank']:
                if mode=='overlap' and area=='flank':continue
                base,y=fq.matrix(source,mode=mode,window=area)
                base=base.sort_values(['condition','rep']).reset_index(drop=True)
                if key is not None:assert key==base.key.to_list()
                key=base.key.to_list()
                v=y.loc[d.landmark,key].to_numpy(dtype=float)
                panels[area]=v/base.depth.to_numpy()*1.e6
            lab[age]=panels
            names[age]=key
        assert all(len(v)==8 for v in names.values())
        valid=fq.windows().set_index('landmark').loc[d.landmark,'wide_clean'].to_numpy()
        yield mode,lab,names,valid,.25

def estimate(v):
    """Estimate average paired difference at each age and its Welch interaction."""
    early,adult=v
    c,m=np.split(early,2)
    u,z=np.split(adult,2)
    delta=m-c
    difference=z-u
    pa=ci(early,True);la=ci(adult,True)
    groups=[-delta,difference]
    out={}
    for key,g in [('paired',groups),('unpaired',[z,-u,-m,c])]:
        effect=sum(x.mean() for x in g)
        var=np.asarray([x.var(ddof=1)/len(x) for x in g])
        df=var.sum()**2/sum(v**2/(len(x)-1) for v,x in zip(var,g))
        width=t.ppf(.975,df)*np.sqrt(var.sum())
        if key=='paired':out.update(interaction=effect,low=effect-width,high=effect+width,df=df)
        else:
            np.testing.assert_allclose(effect,out['interaction'],atol=1e-8)
            out.update(unpaired_low=effect-width,unpaired_high=effect+width)
    return dict(**out,early=pa['estimate'],early_low=pa['low'],early_high=pa['high'],
                adult=la['estimate'],adult_low=la['low'],adult_high=la['high'],
                early_min=delta.min(),early_max=delta.max(),adult_min=difference.min(),adult_max=difference.max(),
                crossed_min=difference.min()-delta.max(),crossed_max=difference.max()-delta.min(),
                p12_n=len(c),adult_n=len(u))

def weights(d):
    w=read(TAB/'timing_weights.tsv.gz')
    samples={}
    for (scope,rule),s in w.groupby(['population','rule']):
        assert s.landmark.isin(d.landmark).all() and s.landmark.is_unique
        a=s.set_index('landmark').reindex(d.landmark)[['upper','lower']].fillna(0.).to_numpy()
        np.testing.assert_allclose(a.sum(axis=0),np.ones(2))
        samples[scope,rule]=a
    # Earlier five-pair result uses a separate set of control covariates including P12 H3K27me3.
    a=read(TAB/'k36_all_weights.tsv.gz')
    for mark,label in [('k36me2','di'),('k36me3','tri')]:
        t0=a[a.mark.eq(mark)&a['mode'].eq('loc')]
        assert t0.landmark.is_unique and t0.landmark.isin(d.landmark).all()
        arr=t0.set_index('landmark').reindex(d.landmark)[['w_high','w_low']].fillna(0.).to_numpy()
        np.testing.assert_allclose(arr.sum(axis=0),np.ones(2))
        samples['primary','earlier_'+label]=arr
    return samples

def execute(method):
    d=broader()
    mix=weights(d)
    estimates=[];library=[];jacks=[]
    for name,source,ids,clean0,pseudo in (from_plots(d) if method=='plot' else from_counts(d)):
        print(name,ids,flush=True)
        for (scope,rule),a in mix.items():
            contrasts={}
            for area in source['P12']:
                good=(clean0 if area in ['outer','flank'] else np.ones(len(d),bool))
                h,l=a[good].T
                h=h/h.sum();l=l/l.sum()
                for stat in ['ratio','meanlog']:
                    vectors=[]
                    for age in ['P12','adult']:
                        y=source[age][area][good]
                        upper=h@y;lower=l@y
                        assert np.isfinite(upper+lower).all() and min(upper.min(),lower.min())>0
                        v=np.log2(upper/lower) if stat=='ratio' else (h-l)@np.log2(pseudo+y)
                        for i,k in enumerate(ids[age]):
                            library.append([scope,rule,name,area,stat,age,k,i%4+1,'ctrl' if i<4 else 'mut',upper[i],lower[i],v[i]])
                        # Conditional on using the indicated P12 batch for baseline matching,
                        # report the other batch only. Leave all adult libraries available.
                        if age=='P12' and rule in ('balance_A','balance_B'):
                            v=v[[2,3,6,7]] if rule=='balance_A' else v[[0,1,4,5]]
                        vectors.append(v)
                    contrasts[area,stat]=vectors
                    test=estimate(vectors)
                    estimates.append(dict(population=scope,rule=rule,mode=name,region=area,summary=stat,**test))
                    if area=='local' and stat=='ratio' and name in ('plot','map30','unique','mono'):
                        for chrom in AUTO:
                            ok=d.chrom.ne(chrom).to_numpy()
                            hi,lo=a[ok].T
                            hi/=hi.sum();lo/=lo.sum()
                            held=[]
                            for age in ['P12','adult']:
                                m=source[age][area][ok]
                                v=np.log2((hi@m)/(lo@m))
                                if age=='P12' and rule in ('balance_A','balance_B'):
                                    v=v[[2,3,6,7]] if rule=='balance_A' else v[[0,1,4,5]]
                                held.append(v)
                            z=estimate(held)
                            jacks.append(dict(population=scope,rule=rule,mode=name,omitted=chrom,
                                            early=z['early'],adult=z['adult'],interaction=z['interaction']))
            for stat in ['ratio','meanlog']:
                b='outer' if method=='plot' else 'flank'
                if b not in source['P12']:continue
                # Use identical observations for the normalized local minus surrounding contrast.
                vectors=[]
                for age in ['P12','adult']:
                    hi,lo=a[clean0].T
                    hi=hi/hi.sum();lo=lo/lo.sum()
                    x=source[age]['local'][clean0]
                    z=source[age][b][clean0]
                    if stat=='ratio':
                        v=np.log2((hi@x)/(lo@x))-np.log2((hi@z)/(lo@z))
                    else:
                        v=(hi-lo)@(np.log2(x+pseudo)-np.log2(z+pseudo))
                    if age=='P12' and rule in ('balance_A','balance_B'):
                        v=v[[2,3,6,7]] if rule=='balance_A' else v[[0,1,4,5]]
                    vectors.append(v)
                estimates.append(dict(population=scope,rule=rule,mode=name,region='local_minus_'+b,summary=stat,**estimate(vectors)))
    libs=pd.DataFrame(library,columns=['population','rule','mode','region','summary','stage','sample','rep','condition','upper','lower','contrast'])
    full=pd.DataFrame(estimates)
    jk=pd.DataFrame(jacks)
    write(libs,TAB/f'timing_{method}_libraries.tsv.gz')
    write(full,TAB/f'timing_{method}_effects.tsv.gz')
    write(jk,TAB/f'timing_{method}_omissions.tsv')
    report=full.query("region=='local' and summary=='ratio' and mode in ['plot','map30','unique','mono']")
    print(report[['population','rule','mode','early','adult','interaction','low','high','unpaired_low','unpaired_high',
                  'crossed_min','crossed_max']].round(3).to_string(index=False))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('method',choices=['plot','raw'])
    execute(p.parse_args().method)
