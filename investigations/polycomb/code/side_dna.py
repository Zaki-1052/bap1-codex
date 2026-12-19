# investigations/polycomb/code/side_dna.py
"""Examine classified DNA modification across the same H3K36me2-selected summit sides."""
from side_response import *
from measure import BASE as TILEBASE
from age_scores import broader
from age_interaction import weights as timing_weights
from scipy.stats import t

SITES=['inner','near','outer']
MODES=['mc','hmc','sum']

def side_inputs():
    x=read(TAB/'side_measures.tsv.gz')
    cols=ecolumns()
    z=[a for s in ('ctrl','mut') for a in tracknames('z',s)]
    assert len(z)==10
    blocks={(r,s):np.zeros((len(x),len(cols)+len(z)+2)) for r in SITES for s in ('left','right')}
    # Each tile's mean covers exactly the same CG positions in every library.
    indices=np.linspace(0,len(x)-1,27,dtype=int)
    for chrom,i in x.groupby('chrom').indices.items():
        d=pd.read_parquet(TILEBASE/'tiles'/f'{chrom}.parquet',columns=['start','nref','ncg',*cols,*z],use_threads=False)
        assert np.array_equal(d.start,np.arange(len(d))*1000)
        cg=d[cols].to_numpy(dtype='f8')
        assert np.array_equal(np.isfinite(cg).all(axis=1),d.ncg.gt(0))
        v=np.column_stack([d.nref,d.ncg,np.nan_to_num(cg)*d.ncg.to_numpy()[:,None],d[z]])
        assert np.isfinite(v).all()
        p=np.vstack([np.zeros(v.shape[1]),np.cumsum(v,axis=0,dtype='f8')])
        loc=x.center.to_numpy()[i]//1000
        pos,rates=cg_grid(chrom)
        for key in blocks:
            a,b=grid.positions(*key)
            size=b-a
            q=p[loc+b]-p[loc+a]
            # Directly compare seven intervals per chromosome, side and distance with common-CG calls.
            for j in np.linspace(0,len(i)-1,7,dtype=int):
                left,right=np.searchsorted(pos,[1000*(loc[j]+a),1000*(loc[j]+b)])
                assert q[j,1]==right-left
                s=rates[left:right].sum(axis=0,dtype='f8')
                np.testing.assert_allclose(s.ravel(),q[j,2:2+len(cols)],atol=1e-5,rtol=1e-6)
            q[:,2:2+len(cols)] /= np.maximum(q[:,1,None],1)
            q[q[:,1]==0,2:2+len(cols)]=np.nan
            q[:,2+len(cols):] /= size
            blocks[key][i]=q
        print(chrom,len(i),'verified',flush=True)
    terms=[]
    for (r,s),q in blocks.items():
        terms.append(pd.concat([x[['landmark','chrom','center']].assign(region=r,side=s),
                   pd.DataFrame(q,columns=['nref','ncg',*cols,*z])],axis=1))
    write(pd.concat(terms,ignore_index=True),TAB/'side_dna_values.tsv.gz',float_format='%.8g')
    m=qc_samples()[['sample_id','batch','sex','condition','stage']]
    assert (m.groupby('stage').size()==8).all()
    write(m,TAB/'side_dna_samples.tsv')

def welch(u,v):
    number=np.array([len(u),len(v)])
    p=np.array([a.var(ddof=1) for a in (u,v)])/number
    est=v.mean()-u.mean()
    if p.sum()==0:return dict(effect=est,low=np.nan,high=np.nan)
    df=p.sum()**2/(p**2/(number-1)).sum()
    q=t.ppf(.975,df)*np.sqrt(p.sum())
    return dict(effect=est,low=est-q,high=est+q)

def readout(a,b,d,key):
    contrasts=[];raw=[]
    q=qc_samples()[['sample_id','batch','condition','stage','sex']]
    for axis,name in enumerate(MODES):
        A,B=(a[:,axis],b[:,axis]) if name!='sum' else (a.sum(axis=1),b.sum(axis=1))
        val=100*(A-B)
        for j,lib in q.iterrows():
            raw.append({**key,'base':name,'sample':lib.sample_id,'upper':100*A[j],'lower':100*B[j],'contrast':val[j]})
        diffs={}
        for scope,use in [('P12',q.stage.eq('P12')),('adult',q.stage.eq('adult')),
                        ('adult_B1',q.stage.eq('adult')&q.batch.eq(1)),('adult_B2',q.stage.eq('adult')&q.batch.eq(2))]:
            c=np.flatnonzero(use&q.condition.eq('control'));m=np.flatnonzero(use&q.condition.eq('mutant'))
            assert len(c)==len(m)>=2 and q.sex.to_numpy()[c].tolist()==q.sex.to_numpy()[m].tolist()
            assert np.array_equal(q.batch.to_numpy()[c],q.batch.to_numpy()[m])
            diff=val[m]-val[c]
            diffs[scope]=diff
            s=ci(np.r_[val[c],val[m]],True);u=welch(val[c],val[m])
            contrasts.append(dict(**key,base=name,scope=scope,n_pools_per_gt=len(diff),
                         high_change=100*(A[m].mean()-A[c].mean()),low_change=100*(B[m].mean()-B[c].mean()),
                         high_ctrl=100*A[c].mean(),low_ctrl=100*B[c].mean(),
                         estimate=s['estimate'],low=s['low'],high=s['high'],unpaired_low=u['low'],unpaired_high=u['high'],
                         min_pair=diff.min(),max_pair=diff.max()))
        v=welch(diffs['P12'],diffs['adult'])
        contrasts.append(dict(**key,base=name,scope='adult_minus_P12',n_pools_per_gt=4,estimate=v['effect'],low=v['low'],high=v['high']))
    return contrasts,raw

def orientation(weights,d,name,x,minimum):
    p=weights.sum(axis=1)
    ncg=x['ncg']
    eligible=(ncg.min(axis=1)>=minimum)
    n_used=int(((p>0)&eligible).sum())
    support=(p*eligible).sum()
    if support<=0:raise ValueError('No positive weight')
    w=(weights*eligible[:,None])/support
    mask=(w.sum(axis=1)>0)
    y=x['signal'][mask]
    assert np.isfinite(y).all()
    a=w[mask,0];b=w[mask,1]
    upper=np.einsum('n,njk->jk',a,y[:,0])+np.einsum('n,njk->jk',b,y[:,1])
    lower=np.einsum('n,njk->jk',a,y[:,1])+np.einsum('n,njk->jk',b,y[:,0])
    measures=[name+'_side_'+k for k in ['ub_d','ac_d','gc']]
    delta=(b-a)@d.loc[mask,measures].to_numpy()
    meta=dict(n=n_used,n_before=int((p>0).sum()),support=support,ess=1/np.sum((a+b)**2),
              ub=delta[0],ac=delta[1],gc=delta[2],min_cg=minimum)
    return upper,lower,meta

def from_sites(data,d):
    stages=[]
    for region in SITES:
        rows=data[data.region.eq(region)]
        q=[rows[rows.side.eq(s)].set_index('landmark').loc[d.landmark] for s in ['left','right']]
        n=np.column_stack([z.ncg for z in q])
        rates=np.stack([cgrates(z) for z in q],axis=1)
        ids=[k for gt in ['ctrl','mut'] for k in tracknames('z',gt)]
        h2a=np.stack([z[ids].to_numpy(dtype='f8') for z in q],axis=1)
        stages.append((region,dict(ncg=n,signal=rates,z=h2a)))
    return dict(stages)

def auxiliary(w,values,key):
    a,b=w.T
    h=(a@values[:,0])+(b@values[:,1])
    l=(b@values[:,0])+(a@values[:,1])
    assert len(h)==10 and (np.r_[h,l]>0).all()
    names=[k for gt in ['ctrl','mut'] for k in tracknames('z',gt)]
    meta=read(R/'investigations/variant/results/bam_metadata.tsv').set_index('track').loc[names]
    cond=meta.condition.to_numpy()
    assert list(cond)==['ctrl']*5+['mut']*5
    res=[];obs=[]
    for method,y in [('ratio',np.log2(h/l)),('meanlog',(a-b)@(np.log2(1+values[:,0])-np.log2(1+values[:,1])))]:
        for i,r in enumerate(meta.itertuples()):
            obs.append({**key,'measure':method,'sample':names[i],'condition':cond[i],'run':r.flowcell_lane,'contrast':y[i]})
        for subset,mask in [('all',np.ones(len(y),bool))]+[(f,meta.flowcell_lane.eq(f).to_numpy()) for f in meta.flowcell_lane.unique()]:
            c=y[mask&(cond=='ctrl')];m=y[mask&(cond=='mut')]
            assert min(len(c),len(m))>0
            z=welch(c,m) if min(len(c),len(m))>=2 else dict(effect=m.mean()-c.mean(),low=np.nan,high=np.nan)
            res.append({**key,'measure':method,'run':subset,'n_control':len(c),'n_mutant':len(m),**z})
    return res,obs

def execute():
    d=read(TAB/'side_measures.tsv.gz')
    data=read(TAB/'side_dna_values.tsv.gz')
    y=from_sites(data,d)
    x=read(TAB/'side_weights.tsv.gz').assign(scope='complete')
    x=x[x.driver.eq('k36me2')]
    extra=read(TAB/'side_refit_weights.tsv.gz')
    extra=extra[extra.scope.isin(['held','within_gene','normal','nonoverlap','no_new'])]
    allweights=pd.concat([x,extra])
    summaries=[];samples=[];variant=[];lib=[]
    for (scope,assignment,match,q),b in allweights.groupby(['scope','region','model','frac']):
        assert b.landmark.is_unique
        w=b.set_index('landmark').reindex(d.landmark)[['left','right']].fillna(0.).to_numpy()
        np.testing.assert_allclose(w.sum(axis=0),[.5,.5])
        for where in SITES:
            if where!=assignment and not (scope=='complete' and match=='local' and q==.25):continue
            key=dict(group=scope,assign=assignment,where=where,match=match,frac=q)
            v,z=auxiliary(w,y[where]['z'],key)
            variant.extend(v);lib.extend(z)
            for minimum in [1,10,30]:
                upper,lower,meta=orientation(w,d,assignment,y[where],minimum)
                u,o=readout(upper,lower,d,{**key,**meta})
                summaries.extend(u);samples.extend(o)
    out=pd.DataFrame(summaries)
    write(out,TAB/'side_dna_effects.tsv.gz')
    write(pd.DataFrame(samples),TAB/'side_dna_libraries.tsv.gz')
    write(pd.DataFrame(variant),TAB/'side_variant_effects.tsv')
    write(pd.DataFrame(lib),TAB/'side_variant_libraries.tsv.gz')
    print(out.query("where==assign and group=='complete' and match=='local' and frac==.25 and min_cg==10")[[
       'where','base','scope','n','support','ub','ac','estimate','low','high']].round(4).to_string(index=False))
    print(pd.DataFrame(variant).query("where==assign and group=='complete' and match=='local' and frac==.25 and measure=='ratio'").round(4).to_string(index=False))

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('stage',choices=['data','test'])
    stage=ap.parse_args().stage
    if stage=='data':side_inputs()
    else:execute()
