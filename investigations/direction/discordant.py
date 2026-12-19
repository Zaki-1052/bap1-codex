# investigations/direction/discordant.py
"""Compare the frequency of modification confined to one read at the same dyad.

Binning by measured total after holding a score difference fixed does not
balance the actual DNA amounts. Test a different, exact restriction. Under
one strand odds ratio per oriented 8-mer, expected discordance of one sign
is a multiple of the other sign within every such stratum. The multiple
is allowed to vary among motifs. These products use distinct positions
on the two sides and also, where possible, distinct samples.
"""
from paired import *
from atlas_orientation import same,counts
from same_sites import measure
from summarize import ranges
from statsmodels.stats.contingency_tables import StratifiedTable

CLASSES=['both','opposed','Astrong','TMstrong','shift']
G=['gain','loss']
METRICS=['n','favored','other','mean','one','plus','high_only','low_only']
SUMMARY=['oriented','high_pct','other_pct','mean','one_fraction','favorable_discordance','orientation_log_odds',
         'favored_coordinate_is_plus']
TAGS=['series','rule','animal','class_name','screen','group','omit']
MH=['by_exposure','MH','shared_motifs','shared_pairs','info','effective_weight']


def records(d,stage):
    if stage=='granule':
        rows=read(TAB/'atlas_counts.tsv').query("category=='Granule'")
        assert len(rows)==96
        for h in [0,1]:
            block=counts('Granule',h)
            k=np.flatnonzero(block[:,:,1].min(1)>0)
            yield 'aggregate',h,k,block[k]
            sample=[same(v) for v in rows[rows.half==h].itertuples()]
            ix,mat=[np.concatenate(data) for data in zip(*sample)]
            yield 'one_pair',h,ix[(mat[:,:,1]==1).all(1)],mat[(mat[:,:,1]==1).all(1)]
            yield 'same_cell',h,ix,mat
    if stage=='nano':
        q=d['nano'].reshape(len(d['pos']),2,2,2,7).sum(2,dtype='i4')
        k=np.flatnonzero(d['nano_main'])
        for m in [0,1]:
            y=q[k,m]
            for name,idx in [('T',2),('H',1)]:
                values=np.stack([y[:,:,:idx].sum(2),y[:,:,:3].sum(2)],axis=-1)
                yield name,m,k,values
    if stage in ['WGBS','TAB','Li39']:
        value,valid=measure(d,stage)
        common=valid&(value[...,1].min((1,2,3))>=1)
        for i,name in enumerate(['7w','79w'] if stage!='Li39' else ['WT','KO']):
            for m in [0,1]:
                rate,depth=np.moveaxis(value[:,i,m],2,0)
                k=np.flatnonzero(common)
                assert np.nanmin(rate)>=0 and .5<np.nanmax(rate)<=1.
                # same_sites.measure gives a fraction, not the percent used in paired.measurement.
                z=np.stack([np.rint(rate[k]*depth[k]),depth[k]],axis=2)
                np.testing.assert_allclose(z[:,:,0]/z[:,:,1],rate[k],atol=1.e-8)
                yield name,m,k,z
                keep=(depth[k].min(1)>=3)
                yield name+'_depth3',m,k[keep],z[keep]


def combine(x,y,check=False):
    # x and y are each an array of cells by site count, means and two
    # discordance probabilities summed across observations in each cell.
    valid=(x[:,0]>0)&(y[:,0]>0)
    x=x[valid];y=y[valid]
    if len(x)==0:return None
    left=x[:,-2]*y[:,-1]
    right=x[:,-1]*y[:,-2]
    exposure=x[:,0]+y[:,0]
    discordance=x[:,-2:].sum(1)+y[:,-2:].sum(1)
    take=discordance>0
    f=np.sum(left/exposure);r=np.sum(right/exposure)
    pos=np.sum(left[take]/discordance[take]);neg=np.sum(right[take]/discordance[take])
    if min(f,r,pos,neg)<=0:return None
    if check:
        z=np.stack([x[take,-2:],y[take,-2:]],axis=1).transpose(1,2,0)
        expected=StratifiedTable(z,shift_zeros=False).oddsratio_pooled
        np.testing.assert_allclose(pos/neg,expected,atol=1.e-8,rtol=1.e-10)
    weight=(left+right)/exposure
    return np.array([np.log2(f/r),np.log2(pos/neg),valid.sum(),np.sum(np.minimum(x[:,0],y[:,0])),
                     weight.sum(),weight.sum()**2/(weight@weight)])


def pack(d,ix,z,labels,stage,key,m,output):
    assert z.shape==(len(ix),2,2) and np.all(z[:,:,1]>0) and np.all(z[:,:,0]<=z[:,:,1])
    for name,member,orientation,_,_ in labels:
        keep=member[ix]
        ids=ix[keep]
        w=d['shift' if name=='shift' else 'code'][ids].astype('i8')
        side=(orientation[ids]<0).astype('i4')
        chrom=d['chrom'][ids].astype('i8')
        rate=z[keep,:,0]/z[keep,:,1]
        high=np.where(side==0,rate[:,0],rate[:,1])
        low=np.where(side==1,rate[:,0],rate[:,1])
        one=(z[keep,:,1]==1).all(1)
        count=np.column_stack([np.ones(len(w)),high,low,(high+low)/2,one,1-side,high*(1-low),(1-high)*low])
        np.testing.assert_allclose(count[:,-2]-count[:,-1],high-low,atol=1e-8)
        if key=='one_pair':
            assert one.all() and np.all(count[:,-2:]==np.rint(count[:,-2:]))
        motifs=np.flatnonzero(np.bincount(w,minlength=4096)>0)
        rid=np.searchsorted(motifs,w)
        n=len(motifs)
        for s in ORDER:
            sums=[]
            for group in G:
                flag=d['sets'][group,s][ids]
                loc=(chrom[flag]-1)*n+rid[flag]
                support=np.vstack([np.bincount(loc,weights=v,minlength=19*n) for v in count[flag].T])
                totals=support.T.reshape(19,n,-1)
                assert totals[:,:,0].sum()==flag.sum()
                sums.append(totals)
            short=np.zeros((2,19,4096,len(METRICS)),dtype='f8')
            short[:,:,motifs,:]=np.stack(sums)
            # Iterate unique source group blocks sequentially to bound memory.
            output[name,s,m]=short


def compare(stage,key,sums):
    rows=[];compare=[];omitted=[]
    for name in CLASSES:
        for s in ORDER:
            d=[sums[name,s,m] for m in (0,1)]
            total=[v.sum(1) for v in d]
            for k in range(20):
                a,b=[v if k==0 else v-w[:,k-1] for v,w in zip(total,d)]
                # Remove rows with zero mass in both arms for efficiency.
                ok=(a[:,:,0].sum(0)+b[:,:,0].sum(0))>0
                a=a[:,ok];b=b[:,ok]
                meta=dict(series=stage,rule=key,class_name=name,screen=s,omit=k)
                for m,v in [('1',a),('2',b),('joint',a+b)]:
                    for j,group in enumerate(G):
                        values=v[j].sum(0)
                        rows.append(dict(**meta,animal=m,group=group,**dict(zip(METRICS,values))))
                for label,x,y in [('1',a[0],a[1]),('2',b[0],b[1]),('1vs2',a[0],b[1]),('2vs1',b[0],a[1]),
                                  ('joint',a[0]+b[0],a[1]+b[1])]:
                    est=combine(x,y,check=k==0 and s=='11')
                    h=dict(**meta,animal=label)
                    if est is None:omitted.append(h)
                    else:compare.append(dict(**h,**dict(zip(MH,est))))
    return pd.DataFrame(rows),pd.DataFrame(compare),omitted


def table(df,cols,by):
    names=['series','rule','class_name','animal',*by]
    rows=[]
    for key,t in df.groupby(names,sort=False):
        if len(t)!=80:continue
        vals=t.sort_values(['screen','omit'])[cols].to_numpy().reshape(4,20,-1)
        if not np.isfinite(vals).all():continue
        v=ranges(vals)
        for j,label in enumerate(cols):
            rows.append(dict(**dict(zip(names,key)),metric=label,**{k:x[j] for k,x in v.items()}))
    return pd.DataFrame(rows)


def evaluate(stage):
    stages=[stage] if stage in ['WGBS','TAB'] else []
    fields=['pos','chrom','grid','code','shift','masks','he','depth','exact']
    if stage=='nano':fields+=['nano','nano_main']
    d=data(fields=fields,stages=stages)
    tests=[v for v in classes(d) if v[0] in CLASSES]
    results=[];checks=[];issues=[];batch={}
    for label,m,ix,z in records(d,stage):
        t=monotonic()
        if label not in batch:batch[label]={}
        pack(d,ix,z,tests,stage,label,m,batch[label])
        if m==1:
            a,b,c=compare(stage,label,batch.pop(label))
            results.append(a);checks.append(b);issues.extend(c)
        print(stage,label,m,len(ix),round(monotonic()-t,2),flush=True)
    assert not batch
    raw=pd.concat(results,ignore_index=True)
    z=pd.concat(checks,ignore_index=True)
    write(raw,TAB/f'discordant_{stage}_counts.tsv.gz',float_format='%.12g')
    write(z,TAB/f'discordant_{stage}_estimates.tsv.gz',float_format='%.12g')
    write(pd.DataFrame(issues,columns=[k for k in TAGS if k!='group']),TAB/f'discordant_{stage}_missing.tsv')
    i=['series','rule','class_name','screen','omit']
    pairs=z[z.animal.isin(['1vs2','2vs1'])].groupby(i,as_index=False)
    combined=pairs[MH].mean()
    add=combined[pairs.size()['size']==2].copy()
    add['animal']='cross'
    z=pd.concat([z,add],ignore_index=True)
    direct=table(z,MH,[])
    write(direct,TAB/f'discordant_{stage}.tsv.gz',float_format='%.10g')
    n=raw['n']
    avg=raw['favored']+raw['other']
    raw['oriented']=100*(raw.favored-raw.other)/n
    raw['high_pct']=100*raw.favored/n
    raw['other_pct']=100*raw.other/n
    raw['mean']=50*avg/n
    raw['one_fraction']=raw.one/n
    raw['favorable_discordance']=100*raw.high_only/(raw.high_only+raw.low_only)
    supported=(raw.high_only>0)&(raw.low_only>0)
    raw['orientation_log_odds']=np.nan
    raw.loc[supported,'orientation_log_odds']=np.log2(raw.high_only[supported]/raw.low_only[supported])
    raw['favored_coordinate_is_plus']=raw.plus/n
    side=table(raw,SUMMARY,['group'])
    write(side,TAB/f'discordant_{stage}_oriented.tsv.gz',float_format='%.10g')
    print(direct.query("animal in ['joint','cross'] and metric=='by_exposure'").pivot(
          index=['rule','animal'],columns='class_name',values='value').round(3).to_string())
    print(side.query("animal=='joint' and metric=='favorable_discordance'").pivot(
          index=['rule','group'],columns='class_name',values='value').round(2).to_string())


def verify():
    rng=np.random.default_rng(1474)
    offset=rng.normal(size=231)
    # Each motif has different strand odds. In both developmental
    # trajectories the odds shift is identical within motif.
    t=rng.uniform(-4,4,(2,231))
    number=rng.integers(1,25,size=t.shape)
    def observed(delta):
        m=1/(1+np.exp(-t))
        u=1/(1+np.exp(-t-offset-delta))
        return np.stack([number,u*(1-m)*number,(1-u)*m*number],axis=2)
    a,b=observed(0.)
    np.testing.assert_allclose(combine(a,b,True)[:2],0.,atol=1.e-8)
    a,_=observed(1.2)
    np.testing.assert_allclose(combine(a,b,True)[:2],1.2/np.log(2),atol=1.e-8)
    print('Zero and known motif-conditioned odds ratios verified against analytical examples and Statsmodels.')


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('stage',choices=['granule','WGBS','TAB','nano','Li39','test'])
    stage=p.parse_args().stage
    if stage=='test':verify()
    else:evaluate(stage)
