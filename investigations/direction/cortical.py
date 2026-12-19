# investigations/direction/cortical.py
"""P0 and P39 conditional Dnmt3a comparison on cortical vs cerebellar trajectories.

The literature-based cortical design is rebuilt from the separate strands.
The P39 control pool and the three P0 controls not used to classify each
window supply the state measurements. Mutants are never used in selection.
"""
from paired import *
from scipy.stats import t
import argparse

LOC=KEEP/'Li'
OUTPUT=KEEP/'cortex'
FITTED=['intercept','A','B','TM','D1','shiftA','shiftTM']
LABELS=['P0_control','P0_mutant','P39_control','P39_mutant','early_effect','late_effect','control_age',
        'mutant_age','interaction']
SCOPES=['paired1','paired3','P39only']
RULES=['strong','aligned','opposed','shifted']
GROUPS=['gain','loss','stable']
KEY=['tissue','group','split','rule','mode']


def inputs():
    members=pd.concat([read(TAB/f'files_li_{tag}.tsv') for tag in ['P39','P0']],ignore_index=True)
    assert list(members.gsm)==pub.LI
    for r in members.itertuples():
        assert hash_file(LOC/(r.gsm+'.npz'))==r.sha256
    catalog=read(RD/'li_methylc_sources.tsv').set_index('gsm').loc[pub.LI]
    assert catalog.title.tolist()==['MethylC-seq_'+tag+'_rep'+str(i+1) for tag,num in
      [('P39_Control',2),('P39_Dnmt3a_cKO',2),('P0_Control',6),('P0_Dnmt3a_cKO',2)] for i in range(num)]
    assert catalog['sample'].str.contains('Sex: male').all()
    print(catalog[['title','pooled','series']].to_string(),flush=True)
    return members


def observations(c,sub):
    arrays=[]
    for name in pub.LI:
        with np.load(LOC/f'{name}.npz') as h:arrays.append(h[c][sub])
    arr=np.stack(arrays,axis=1).astype('i4')
    assert np.all(arr>=0) and np.all(arr[:,:,:,0]<=arr[:,:,:,1])
    return arr


def assignment(x,g,arr):
    z=arr.sum(2)
    n=z[:,:,1]
    valid=(n[:,:2].min(1)>=5)&(n[:,4:10].min(1)>=2)
    y=np.divide(100.*z[:,:,0],n,where=n>0,out=np.full(n.shape,np.nan))
    count=np.bincount(g[valid],minlength=len(x))
    normal=np.column_stack([np.bincount(g[valid],weights=y[valid,k],minlength=len(x)) for k in [0,1,4,5,6,7,8,9]])
    normal=normal/np.maximum(1,count[:,None])
    good=(count>=5)&x.wide.to_numpy()
    for split in ORDER:
        e,a=map(int,split)
        early=np.arange(e+1,8,2)
        late=a-1
        sel=normal[:,late]-normal[:,early].mean(1)
        held=[np.arange(6-e,10,2),np.arange(10,12),np.array([2-a]),np.array([2,3])]
        assert sorted(np.r_[held[0],early+2])==list(range(4,10)) and held[2].item()!=late
        groups=dict(gain=sel>=20,loss=sel<=-20,stable=abs(sel)<=5)
        yield split,held,good,valid,groups


from functools import lru_cache

@lru_cache(maxsize=1)
def profile_basis():
    return strand_profiles(np.arange(4096))[:,[0,1,2,6]]


def orient(code,shift):
    p=profile_basis()
    a=p[code,0];d=np.sign(a);b=d*p[code,2]
    return np.column_stack([np.ones(len(code)),p[code],p[shift][:,[0,2]]]),{
          'strong':d*(abs(a)>=2),'aligned':d*((abs(a)>=1)&(b>=.5)),
          'opposed':d*((abs(a)>=1)&(b<=-.5)),
          'shifted':np.sign(p[shift,0])*(abs(p[shift,0])>=2)}


def collect(c,frames):
    x,m,pos,sub,g,code,shift,_=pop.prepare(c,frames)
    v=observations(c,sub)
    n=v[...,1]
    z=np.divide(v[...,0],n,out=np.full(n.shape,np.nan),where=n>0)
    b=n.min((1,2))
    selectors={'paired1':b>=1,'paired3':b>=3,'P39only':n[:,:4].min((1,2))>=1}
    slopes=[];levels=[];words=[]
    for split,held,good,valid,groups in assignment(x,g,v):
        for tissue in ['cortex','cerebellum']:
            for label in GROUPS:
                region=(groups[label] if tissue=='cortex' else m[label,split])&good
                for rule,flag in selectors.items():
                    use=np.flatnonzero(region[g]&flag&valid)
                    if len(use)<12:raise ValueError((c,tissue,label,rule,len(use)))
                    design,directions=orient(code[use],shift[use])
                    test=held[2:] if rule=='P39only' else held
                    # Per-library fractions and the age and genotype specific means.
                    raw=z[use]
                    y=np.stack([raw[:,j].mean(1) for j in test],axis=1)
                    assert np.isfinite(y).all() and y.max()<=1 and y.min()>=0
                    delta=100*(y[:,:,0]-y[:,:,1])
                    meta=dict(chrom=c,group=label,split=split,tissue=tissue,rule=rule,
                              windows=int(region.sum()),covered_windows=len(np.unique(g[use])),sites=len(use))
                    a=np.column_stack([design,delta])
                    cp=a.T@a
                    if c in ['chr1','chr19'] and label=='gain':
                        np.testing.assert_allclose(np.linalg.lstsq(design,delta,rcond=None)[0],
                             np.linalg.solve(cp[:7,:7],cp[:7,7:]),atol=1.e-7)
                    entry=np.zeros((11,11))
                    entry[:len(cp),:len(cp)]=cp
                    slopes.append(dict(**meta,mode='fit',index=len(words)))
                    words.append(entry)
                    levels.append(dict(**meta,mode='all',n=len(use),
                            **{f'mean{i}':q.sum() for i,q in enumerate(100*y.mean(2).T)}))
                    for which,direction in directions.items():
                        inc=direction!=0
                        j=np.flatnonzero(inc)
                        sign=direction[j]<0
                        high=y[j,:,sign.astype(int)]
                        low=y[j,:,(~sign).astype(int)]
                        row=dict(**meta,mode=which,n=len(j))
                        for key,w in [('high',high),('low',low),('gap',high-low),('positive',high*(1-low)),('negative',low*(1-high))]:
                            for i,col in enumerate(w.T):row[key+str(i)]=100*col.sum()
                        levels.append(row)
    return pd.DataFrame(slopes),np.stack(words),pd.DataFrame(levels)


def results(v,short):
    if short:return ['P39_control','P39_mutant','late_effect'],np.concatenate([v,v[:,1:2]-v[:,0:1]],axis=1)
    e0,m0,e1,m1=v.transpose(1,0,2)
    return LABELS,np.stack([e0,m0,e1,m1,m0-e0,m1-e1,e1-e0,m1-m0,(m1-e1)-(m0-e0)],axis=1)


def jackknife(x):return np.concatenate([x.sum(0,keepdims=True),x.sum(0,keepdims=True)-x],axis=0)


def summarize(rows,cp,obs):
    statistics=[]
    table=defaultdict(list)
    for spec,q in pd.concat([rows,obs],ignore_index=True).groupby(KEY,sort=False):
        tissue,group,split,rule,method=spec
        short=rule=='P39only'
        n=2 if short else 4
        assert list(q.chrom)==AUTO
        if method=='fit':
            z=jackknife(cp[q['index'].astype(int)])
            assert np.linalg.cond(z[:,:7,:7]).max()<1.e4
            x=np.linalg.solve(z[:,:7,:7],z[:,:7,7:7+n]).transpose(0,2,1)
            features=FITTED
            mass=int(q.sites.sum())
        else:
            mass=int(q.n.sum())
            m=jackknife(q.n.to_numpy())
            features=['mean'] if method=='all' else ['high','low','gap','positive','negative']
            if m.min()<50:raise ValueError(spec)
            x=np.stack([jackknife(q[[key+str(i) for i in range(n)]].to_numpy())/m[:,None] for key in features],axis=2)
            if method!='all':
                np.testing.assert_allclose(x[:,:,0]-x[:,:,1],x[:,:,2],atol=1.e-7)
                np.testing.assert_allclose(x[:,:,3]-x[:,:,4],x[:,:,2],atol=1.e-7)
                # Averages of p and q over sites may be positive with no
                # discordance after a particular chromosome omission.
                if min(x[:,:,3].min(),x[:,:,4].min())>0:
                    x=np.concatenate([x,np.log2(x[:,:,3:4]/x[:,:,4:5])],axis=2)
                    features=features+['log2_odds']
        labels,contrasts=results(x,short)
        for j,metric in enumerate(features):
            for i,name in enumerate(labels):
                key=(tissue,group,rule,method,metric,name)
                v=contrasts[:,i,j]
                table[key].append(v)
                statistics.append(dict(tissue=tissue,group=group,rule=rule,mode=method,metric=metric,contrast=name,
                     split=split,value=v[0],sites=mass,covered_windows_before_orientation=q.covered_windows.sum()))
    output=[]
    for key,values in table.items():
        assert len(values)==4
        scores=np.stack(values)
        point=scores.mean(0)
        half=t.ppf(.975,18)*np.sqrt(18)*point[1:].std()
        output.append(dict(zip(['tissue','group','rule','mode','metric','contrast'],key))|
                      dict(value=point[0],lo=point[0]-half,hi=point[0]+half,split_min=scores[:,0].min(),split_max=scores[:,0].max()))
    out=pd.DataFrame(output)
    write(out,TAB/'cortical_effects.tsv.gz')
    write(pd.DataFrame(statistics),TAB/'cortical_splits.tsv.gz')
    print(out.query("rule=='paired1' and ((mode=='fit' and metric=='A') or (metric=='gap' and mode!='shifted') or mode=='all')").pivot(
          index=['tissue','group','mode','metric'],columns='contrast',values='value').round(3).to_string(),flush=True)


def run():
    sources=inputs()
    OUTPUT.mkdir(exist_ok=True,parents=True)
    frames=pop.regions()
    rows=[];cp=[];obs=[]
    signature=dict(parser=hash_file(Path(__file__)),files=hash_file(TAB/'files_li_P0.tsv'),late=hash_file(TAB/'files_li_P39.tsv'),
                   samples=hash_file(RD/'li_methylc_sources.tsv'),profile=hash_file(pub.TAB/'profile_hash.tsv'))
    for c in AUTO:
        base=OUTPUT/c
        record=base.with_suffix('.json')
        if record.exists():
            meta=json.loads(record.read_text())
            assert meta['signature']==signature and meta['hash']==hash_file(base.with_suffix('.npz'))
            with np.load(base.with_suffix('.npz')) as v:
                a=pd.DataFrame(json.loads(str(v['info'])))
                z=v['gram'];b=pd.DataFrame(json.loads(str(v['levels'])))
        else:
            a,z,b=collect(c,frames)
            np.savez_compressed(base.with_suffix('.npz'),gram=z,info=a.to_json(orient='records',double_precision=15),
                                levels=b.to_json(orient='records',double_precision=15))
            meta=dict(signature=signature,hash=hash_file(base.with_suffix('.npz')))
            record.write_text(json.dumps(meta))
        assert len(z)==len(a) and (a['index'].values==np.arange(len(a))).all()
        a['index']+=sum(len(k) for k in cp)
        rows.append(a);cp.append(z);obs.append(b)
        print(c,len(z),flush=True)
    a=pd.concat(rows,ignore_index=True)
    m=np.concatenate(cp)
    b=pd.concat(obs,ignore_index=True)
    write(a,TAB/'cortical_design.tsv.gz')
    write(b,TAB/'cortical_numerators.tsv.gz')
    np.savez_compressed(TAB/'cortical_gram.npz',gram=m)
    summarize(a,m,b)


if __name__=='__main__':run()
