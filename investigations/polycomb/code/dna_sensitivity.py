# investigations/polycomb/code/dna_sensitivity.py
"""Repeat K36-selected contrasts at exactly the same sites after the late-output export."""
from dna_recount import *
from side_evidence import effect,welch4,paired_weights,chromosome_draws,oriented

KEYS=['mc','hmc','sum','full','unknown','depth','excluded']
COHORT={ 'P12':list(range(8)), 'adult':list(range(8,16)),
         'adult_B1':[8,10,12,14], 'adult_B2':[9,11,13,15] }
SELECT=['complete','within_gene','nonoverlap','b1','b2','full','full_B2','no_pair1']
def center_weights():
    y=read(TAB/'timing_weights.tsv.gz')
    x=y[y.population.eq('primary')&y.rule.eq('base')].set_index('landmark')
    groups={'timing':x[['upper','lower']].to_numpy()}
    q=read(TAB/'joint_weights_all.tsv.gz')
    q=q[q.test.eq('combined')&q['mode'].eq('loc')].set_index('landmark')
    groups['joint_five']=q[['w_high','w_low']].reindex(x.index).fillna(0).to_numpy()
    t=read(TAB/'six_weights.tsv.gz')
    for k in ['k36me2_balanced','joint_all6_reestimated']:
        z=t[t.scope.eq('all')&t.contrast.eq(k)].set_index('landmark')
        assert z.index.is_unique and z.index.isin(x.index).all()
        groups[k]=z[['high','low']].reindex(x.index).fillna(0).to_numpy()
    for k in groups:np.testing.assert_allclose(groups[k].sum(axis=0),[1.,1.])
    return x.index,groups

def selected(d,cols):
    out={}
    for k in KEYS:
        if k=='sum':out[k]=out['mc']+out['hmc']
        elif k+'_'+cols[0] in d:out[k]=d[[k+'_'+s for s in cols]].to_numpy(float)
    return out

def center(d,m,design):
    ids,groups=design
    main=d[d.region.eq('center')].set_index('landmark').loc[ids].reset_index()
    z=selected(main,m.sample_id.tolist())
    for tag,w in groups.items():
        keep=main.ncg.gt(0).to_numpy()
        a,b=w.T
        h=a*keep;l=b*keep
        fraction=(h.sum()+l.sum())/2
        h/=h.sum();l/=l.sum()
        draws=chromosome_draws(main.chrom.to_numpy())
        high_draws=draws(h[:,None]);low_draws=draws(l[:,None])
        k0=(a+b)>0
        stats=dict(group=tag,region='center',min_cg=1,n0=k0.sum(),n=(k0&keep).sum(),support=fraction,
                   ess=1/np.sum(((h+l)/2)**2),upper_n=(h>0).sum(),lower_n=(l>0).sum(),
                   high_fraction=(a*keep).sum(),low_fraction=(b*keep).sum())
        for mark,vals in z.items():
            y=vals.copy()
            assert np.isfinite(y[keep]).all()
            y[~keep]=0
            upper=h@y;lower=l@y
            boot=draws(h[:,None]*y)/high_draws-draws(l[:,None]*y)/low_draws
            yield stats,mark,upper,lower,boot

def sides(d,m,frozen,mode):
    for region in REGIONS:
        part=d[d.region.eq(region)]
        a=part[part.side.eq('left')].reset_index(drop=True)
        b=part[part.side.eq('right')].reset_index(drop=True)
        assert a.landmark.equals(b.landmark) and a.landmark.is_unique
        score=[selected(z,m.sample_id.tolist()) for z in [a,b]]
        for name in SELECT:
            w=frozen[name,region]
            for threshold in ([1,10,30] if name=='complete' and mode in ['equal','legacy'] else [10]):
                ok=(a.ncg.ge(threshold)&b.ncg.ge(threshold)).to_numpy()
                ix,v,meta=paired_weights(a.landmark,w,ok)
                assert meta['n']>40
                draw=chromosome_draws(a.chrom.to_numpy()[ix])
                denominator=draw(v.sum(axis=1,keepdims=True))
                for k in score[0]:
                    values=np.stack([s[k][ix] for s in score],axis=1)
                    assert np.isfinite(values).all()
                    high,low=oriented(v,values)
                    result=dict(group=name,region=region,min_cg=threshold,**meta)
                    yield result,k,high.sum(axis=0),low.sum(axis=0),draw(high-low)/denominator

def evaluate(context,mark,h,l,space,m):
    unit='reads_per_dyad' if mark in ['depth','excluded'] else 'percentage_points'
    scale=1 if unit=='reads_per_dyad' else 100.
    a=h*scale;b=l*scale;v=a-b;boot=space*scale
    assert np.isfinite(boot).all() and np.isfinite(v).all()
    common=dict(**context,base=mark,units=unit)
    samples=[];rows=[]
    for i,r in m.iterrows():
        samples.append(dict(**common,sample=r.sample_id,upper=a[i],lower=b[i],contrast=v[i]))
    effects={};diffs={}
    for key,idx in COHORT.items():
        cohort=m.iloc[idx]
        n=len(idx)//2
        assert cohort.condition.tolist()==['control']*n+['mutant']*n
        assert cohort.sex.tolist()[:n]==cohort.sex.tolist()[n:]
        if key.startswith('adult_B'):assert cohort.batch.eq(int(key[-1])).all()
        z=v[idx]
        upper=a[idx];lower=b[idx]
        estimates=effect(z,boot[:,idx])
        effects[key]=z[n:]-z[:n]
        diffs[key]=(boot[:,idx[n:]]-boot[:,idx[:n]]).mean(axis=1)
        rows.append(dict(**common,cohort=key,upper_change=upper[n:].mean()-upper[:n].mean(),
                         lower_change=lower[n:].mean()-lower[:n].mean(),**estimates))
    for after,before in [('adult','P12'),('adult_B2','adult_B1')]:
        x=effects[after];y=effects[before]
        lo,hi=welch4([x,y],[1,-1])
        g,h=np.quantile(diffs[after]-diffs[before],[.025,.975])
        rows.append(dict(**common,cohort=after+'_minus_'+before,estimate=x.mean()-y.mean(),low=lo,high=hi,
                        chr_low=g,chr_high=h))
    return rows,samples

def validation(x):
    old=read(TAB/'side_dna_resampled_adjusted.tsv.gz')
    q=x[x['mode'].eq('legacy')&x.region.ne('center')].copy()
    ref=old[old['assign'].eq(old['where'])].rename(columns={'assign':'region'})
    keys=['group','region','min_cg','base','cohort']
    pairs=q.merge(ref,on=keys,validate='1:1')
    assert len(pairs)==len(q)
    for k in ['estimate','low','high','chr_low','chr_high','support']:
        np.testing.assert_allclose(pairs[k+'_x'],pairs[k+'_y'],atol=2e-6,equal_nan=True)
    print('Original side estimates and intervals reproduced directly',len(pairs),flush=True)
    b=read(TAB/'six_cg_by_batch.tsv')
    for t in ['k36me2_balanced','joint_all6_reestimated']:
        u=b[b.scope.eq('all')&b.contrast.eq(t)].set_index('mark_cg')
        for tag in [1,2]:
            z=x[x['mode'].eq('legacy')&x.group.eq(t)&x.cohort.eq('adult_B'+str(tag))].set_index('base')
            np.testing.assert_allclose(z.loc[u.index,'estimate'],u['batch'+str(tag)]*100,atol=1.e-6)
    print('Original six-pair center estimates reproduced for each adult batch',flush=True)
    old_joint=read(TAB/'joint_effects_all.tsv.gz')
    old_joint=old_joint[old_joint.test.eq('combined')&old_joint['mode'].eq('loc')].set_index('feature')
    q=x[x['mode'].eq('legacy')&x.group.eq('joint_five')&x.cohort.eq('adult')].set_index('base')
    for mark in ['mc','hmc','sum']:
        np.testing.assert_allclose(q.loc[mark,'estimate'],100*old_joint.loc[mark+'_d','difference'],atol=1e-5)
    print('Original five-pair center estimate reproduced',flush=True)
    v=x.pivot(index=['mode','group','region','min_cg','cohort'],columns='base',values='estimate')
    np.testing.assert_allclose(v['sum'],v.mc+v.hmc,atol=1e-8)
    relevant=v['full'].notna()
    np.testing.assert_allclose(v['full'][relevant],(v['sum']+v.unknown)[relevant],atol=1e-8)
    return v

def run():
    m=qc_samples()
    info=read(TAB/'quant_regions_retained.tsv')
    weights=fixed_weights(True)
    design=center_weights()
    rows=[];samples=[]
    for _,r in info.iterrows():
        mode=r['mode']
        p=DATA/(mode+'.parquet')
        assert p.name==Path(r.retained).name and hash_file(p)==r.sha256
        d=pd.read_parquet(p,use_threads=False)
        for method in [center(d,m,design),sides(d,m,weights,mode)]:
            for attrs,mark,high,low,boot in method:
                out,libs=evaluate(dict(mode=mode,**attrs),mark,high,low,boot,m)
                rows+=out;samples+=libs
        print(mode,len(rows),flush=True)
    x=pd.DataFrame(rows);y=pd.DataFrame(samples)
    v=validation(x)
    write(x,TAB/'quant_regions_effects.tsv.gz')
    write(y,TAB/'quant_regions_samples.tsv.gz')
    report=v.reset_index()
    write(report,TAB/'quant_regions_summary.tsv')
    show=report[(report.region.eq('outer')&report.min_cg.eq(10)&report.group.eq('complete'))|
        (report['mode'].eq('equal')&report.region.eq('outer')&report.group.isin(['b1','b2']))|
        (report['mode'].eq('equal')&report.region.eq('center'))]
    print(show[show.cohort.str.startswith('adult')&~show.cohort.str.contains('minus')].round(5).to_string(index=False))
if __name__=='__main__':run()
