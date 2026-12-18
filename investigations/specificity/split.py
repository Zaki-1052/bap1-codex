# investigations/specificity/split.py
"""Discovery and held-out ATAC changes in two adult collection groups at independently defined sites."""
from prepare import *
from measure import ecolumns,cgrates
from scipy.stats import t,spearmanr

FRAG=R/'investigations/fragments/results'
BAMS=W/'retained/fragments/counts'
INDEX=read(FRAG/"ATAC_libraries.tsv")
XCOL=[r.public_name for r in INDEX.itertuples()]
ORDER=sorted(INDEX.collection_date.unique())
assert len(ORDER)==2 and (INDEX.groupby(["collection_date","gt"]).size()==3).all()
PANELS={'frank':W/'retained/development/frank','lineage':W/'retained/lineage/loci'}

def multiple_regions(base):
    q=[]
    for zone in ['core','near','local']:
        z=pd.read_parquet(base/(zone+'.parquet'),columns=['index_anchor','ncg',*ecolumns()])
        n=z.ncg.to_numpy()
        assert np.array_equal(z.index_anchor,z.index)
        raw=np.nan_to_num(cgrates(z))*n[:,None,None]*1000
        assert abs(raw-np.rint(raw)).max()<.2
        q.append((n,np.rint(raw)))
    count,a=q[0]
    nc,b=q[1]
    nt,c=q[2]
    n=nt-nc
    assert (n>=0).all() and np.min(c-b)>=0
    core=a/np.where(count>0,count,np.nan)[:,None,None]/10
    flank=(c-b)/np.where(n>0,n,np.nan)[:,None,None]/10
    g=np.stack([core,flank,core-flank],axis=2)
    return (count>0)&(n>0),np.concatenate([g,g.sum(axis=-1,keepdims=True)],axis=-1).reshape(len(g),16,9)

def counts(panel,name,original,method='unique'):
    file=BAMS/(name+".parquet")
    x=pd.read_parquet(file,filters=[("source","=",panel)],columns=['i','center',method+'_200',method+'_500'])
    assert np.array_equal(x.i,original.index) and np.array_equal(x.center,original.center)
    return x[[method+'_200',method+'_500']].to_numpy()

def get_data(panel):
    base=PANELS[panel]
    s=pd.read_parquet(base/'anchors.parquet')
    valid,y=multiple_regions(base)
    filt=(s.clean&s.distal if panel=='frank' else s.primary).to_numpy()
    assert len(s)==len(y)
    ix=np.flatnonzero(valid&filt)
    raw=np.stack([counts(panel,name,s)[ix] for name in XCOL],axis=1)
    cols=TA.query("mark in ['ub','ac','me3','atac'] and stage in ['adult','P12']").track.to_list()
    signal=pd.read_parquet(base/'near.parquet',columns=cols).iloc[ix].copy().reset_index(drop=True)
    return s.iloc[ix].copy().reset_index(drop=True),raw,y[ix],signal

def contrast(a):
    assert a.shape[0]==16
    diff=a[12:16]-a[8:12]
    delta=diff.mean(axis=0)
    margin=t.ppf(.975,3)*diff.std(axis=0,ddof=1)/2
    return delta,delta-margin,delta+margin

def run():
    measures=[];support=[];secondary=[];libraries=[];signal=[]
    labels=['core_m','core_h','core_sum','flank_m','flank_h','flank_sum','spatial_m','spatial_h','spatial_sum']
    for panel in PANELS:
        s,x,y,h=get_data(panel)
        observed=INDEX['unique'].to_numpy()
        normalized=x/observed[None,:,None]*1.e7
        for span,width in enumerate([401,1001]):
            values=normalized[:,:,span]
            for train,test in [ORDER,ORDER[::-1]]:
                mask=(INDEX.collection_date==train).to_numpy()
                val=~mask
                f=(INDEX['gt']=='mut').to_numpy()
                cases=values[:,mask&f].mean(axis=1)
                controls=values[:,mask&~f].mean(axis=1)
                change=np.log2((cases+1)/(controls+1))
                hold=np.log2((values[:,val&f].mean(axis=1)+1)/(values[:,val&~f].mean(axis=1)+1))
                count=(cases+controls)/2
                for threshold in [2,10]:
                    valid=count>=threshold
                    ix=np.flatnonzero(valid)
                    bins=pd.qcut(change[valid],10,labels=False)
                    assert set(bins)==set(range(10))
                    head=dict(reference=panel,width=width,train=train,test=test,min_signal=threshold)
                    support.append(dict(**head,n_eligible=len(change),n=len(ix),
                        training_mean=count[ix].mean(),rho=spearmanr(change[ix],hold[ix]).statistic))
                    if width==401 and threshold==10:
                        fdata=pd.DataFrame(dict(chrom=s.chrom.iloc[ix],center=s.center.iloc[ix],train=train,
                              train_atac=change[ix],holdout_atac=hold[ix],reference=panel,decile=bins+1))
                        fdata.to_parquet(STORAGE/f"{panel}_split_{ORDER.index(train)}.parquet",index=False)
                    ends={}
                    for decile in range(10):
                        sel=ix[bins==decile]
                        levels=y[sel].mean(axis=0)
                        central=values[sel].mean(axis=0)
                        score=np.log2(central)
                        assert np.isfinite(score).all()
                        ends[decile+1]=(levels,score,len(sel))
                        for j,k in enumerate(XCOL):
                            libraries.append(dict(**head,decile=decile+1,n=len(sel),sample=k,gt=INDEX["gt"].iloc[j],holdout=bool(val[j]),
                               value=score[j],mean_fragments_per_10M=central[j]))
                        info=dict(**head,decile=decile+1,n=len(sel),training=change[sel].mean(),holdout=hold[sel].mean(),
                                  frac_lower=(hold[sel]<0).mean(),frac_higher=(hold[sel]>0).mean())
                        d,lo,hi=contrast(levels)
                        for j,k in enumerate(labels):
                            measures.append(dict(**info,outcome=k,mean_ctrl=levels[8:12,j].mean(),mean_mut=levels[12:,j].mean(),
                                delta=d[j],lo=lo[j],hi=hi[j],early=(levels[4:8,j]-levels[:4,j]).mean()))
                        if threshold==10 and width==401:
                            u=h.iloc[sel].mean(axis=0)
                            for (stage,mark),v in TA.loc[TA.track.isin(h.columns)].groupby(['stage','mark']):
                                sig=np.log2(u[v.track].values)
                                delta=sig[v.condition.eq('mut')].mean()-sig[v.condition.eq('ctrl')].mean()
                                signal.append(dict(**info,stage=stage,mark=mark,delta=delta))
                    lower,l,n1=ends[1]
                    upper,u,n2=ends[10]
                    per=l-u
                    obs=per[val&f].mean()-per[val&~f].mean()
                    d,lo,hi=contrast(lower-upper)
                    for j,k in enumerate(labels):
                        secondary.append(dict(**head,n_low=n1,n_high=n2,outcome=k,difference=d[j],lo=lo[j],hi=hi[j],
                             test_atac=obs,largest_pair=per[val&f].max()-per[val&~f].min()))
    effects=pd.DataFrame(secondary)
    print(effects.query("outcome=='spatial_h'").round(3).to_string(index=False))
    for name,content in [('effects',measures),('support',support),('contrasts',secondary),('marks',signal),('libraries',libraries)]:
        write(pd.DataFrame(content),TAB/f"split_{name}.tsv")

if __name__=="__main__":run()
