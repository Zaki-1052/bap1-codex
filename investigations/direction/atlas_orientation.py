# investigations/direction/atlas_orientation.py
"""Read orientation in granule nuclei, their source groups, and other cerebellar cell classes."""
from paired import *
from atlas import FOLDER
from summarize import ranges

MAIN=['gain','loss']
LABELS=['both','opposed','Astrong','TMstrong','shift']
ATTR=['count','higher','lower','equal','hi','lo','gap','nhi','nlo','mean','reference_plus','both_single']
GROUP=['mode','source','category','class_name']
ORGANIZATIONS=['category','sample','region','half','cell']


def same(row):
    f=FOLDER/f'{row.acc}.npz'
    assert hash_file(f)==row.sha256
    with np.load(f) as h:t,v=h['index'],h['counts']
    i=np.flatnonzero(t[:-1]//2==t[1:]//2)
    assert len(i)==row.pairs and np.all(t[i]%2==0) and np.all(t[i]+1==t[i+1])
    pos=t[i]//2
    z=np.stack([v[i],v[i+1]],axis=1)
    return pos,z


def affinity(a):
    # Supply the offset and keep raw observation denominators.
    n=a[:,:,1].astype('i4')
    assert np.all(n>0)
    y=100.*a[:,:,0]/n
    return y,n


def tables(d,rate,n,index,criteria,unit='cell'):
    for name,flag,sign in criteria:
        good=flag[index]
        loc=index[good]
        side=(sign[loc]<0).astype('i4')
        hi=rate[good,side];lo=rate[good,1-side]
        nh=n[good,side];nl=n[good,1-side]
        high=hi>lo+1.e-9;low=lo>hi+1.e-9
        data=np.column_stack([np.ones(len(loc)),high,low,~(high|low),hi,lo,hi-lo,nh,nl,
                                 (hi+lo)*.5,side==0,(nh==1)&(nl==1)])
        for arm in MAIN:
            for screen in ORDER:
                ok=d['sets'][arm,screen][loc]
                meta=dict(group=arm,screen=screen,class_name=name)
                if unit=='cell':
                    yield dict(**meta,**dict(zip(ATTR,data[ok].sum(0))))
                else:
                    j=d['chrom'][loc[ok]]-1
                    total=np.vstack([np.bincount(j,weights=y,minlength=19) for y in data[ok].T]).T
                    for c,k in enumerate(total,1):
                        yield dict(**meta,ch=c,**dict(zip(ATTR,k)))


def counts(name,h):
    f=FOLDER/f'{name}_{h}.npz'
    roster=read(TAB/'atlas_classes.tsv')
    s=roster[roster.category.eq(name)&roster.half.eq(h)].iloc[0]
    assert hash_file(f)==s.sha256
    with np.load(f) as z:q=z['counts']
    assert q.dtype=='uint32' and (q[:,:,1].min(1)>0).sum()==s.paired
    return q


def collect():
    d=data(fields=['masks','code','shift','chrom'])
    roster=read(TAB/'atlas_counts.tsv')
    keep=[(name,flag,sign) for name,flag,sign,a,t in classes(d) if name in LABELS]
    assert [k for k,*_ in keep]==LABELS
    rows=[];per_cell=[];qc=[]
    for name,g in roster.groupby('category',sort=False):
        active=keep if name=='Granule' else keep[:2]
        total=counts(name,0)+counts(name,1)
        each=[];x=[]
        for row in g.itertuples():
            loc,z=same(row)
            y,n=affinity(z)
            each.append(loc);x.append(z)
            if name=='Granule':
                for t in tables(d,y,n,loc,active):
                    per_cell.append(dict(**t,cell=row.cell,acc=row.acc,origin=row.sample,area=row.region,
                                         half=row.half,cluster=row.cluster))
        ix=np.concatenate(each)
        obs=np.concatenate(x)
        both=total[:,:,1].min(1)>0
        assert both[ix].all()
        qc.append(dict(category=name,source_groups=g['sample'].nunique(),cells=len(g),pairs=len(ix),
                       dyads=len(np.unique(ix)),shared_dyads=both.sum()))
        def emit(z,ids,mode,source):
            y,n=affinity(z)
            entries=tables(d,y,n,ids,active,'chromosome')
            for p in entries:rows.append(dict(**p,mode=mode,source=source,category=name))
        emit(total[both],np.flatnonzero(both),'aggregate','all')
        emit(obs,ix,'same_nucleus','all')
        if name=='Granule':
            one=obs[:,:,1].max(1)==1
            emit(obs[one],ix[one],'one_per_side','all')
            for h in [0,1]:
                sub=counts(name,h)
                has=sub[:,:,1].min(1)>0
                emit(sub[has],np.flatnonzero(has),'aggregate','half'+str(h))
            for field in ['sample','region']:
                for lab,mask in g.groupby(field).indices.items():
                    src=np.concatenate([each[i] for i in mask])
                    vals=np.concatenate([x[i] for i in mask])
                    emit(vals,src,'same_nucleus',str(lab))
        print(name,len(rows),qc[-1],flush=True)
    t=pd.DataFrame(rows)
    write(pd.DataFrame(qc),TAB/'atlas_support.tsv')
    write(pd.DataFrame(per_cell),TAB/'same_nucleus.tsv.gz',float_format='%.12g')
    write(t,TAB/'atlas_strand_chrom.tsv.gz',float_format='%.12g')
    return t


def summarize(d):
    assert not d.duplicated([*GROUP,'screen','group','ch']).any()
    idx=pd.MultiIndex.from_product([ORDER,MAIN,range(1,20)],names=['screen','group','ch'])
    records=[];pairs=[];notes=[]
    for k,s in d.groupby(GROUP):
        tag=dict(zip(GROUP,k))
        a=s.set_index(idx.names).loc[idx,ATTR].to_numpy().reshape(4,2,19,-1)
        total=a.sum(2,keepdims=True)
        y=np.concatenate([total,total-a],axis=2)
        n=y[:,:,:,0]
        if n.min()<30:notes.append(dict(**tag,minimum=n.min()))
        for j,arm in enumerate(MAIN):
            count=n[:,j]
            if count.min()<=0:continue
            z=y[:,j,:,1:]/count[:,:,None]
            np.testing.assert_allclose(z[:,:,3]-z[:,:,4],z[:,:,5],atol=1.e-8)
            np.testing.assert_allclose(z[:,:,:3].sum(2),1.,atol=1.e-8)
            for l,screen in enumerate(ORDER):
                pairs.append(dict(**tag,arm=arm,screen=screen,
                         **{v:int(y[l,j,0,i]) for i,v in enumerate(ATTR[:4])},
                         **dict(zip(ATTR[4:],z[l,0,3:]))))
            for m,label in enumerate(ATTR[1:]):
                records.append(dict(**tag,arm=arm,quantity=label,n_min=int(count[:,0].min()),
                            n_max=int(count[:,0].max()),**ranges(z[:,:,m])))
        if n.min()>0:
            diff=y[:,0,:,1:]/n[:,0,:,None]-y[:,1,:,1:]/n[:,1,:,None]
            for m,label in enumerate(ATTR[1:]):
                records.append(dict(**tag,arm='gain_minus_loss',quantity=label,**ranges(diff[:,:,m])))
    a=pd.DataFrame(records)
    write(a,TAB/'atlas_orientation.tsv.gz',float_format='%.10g')
    write(pd.DataFrame(pairs),TAB/'atlas_orientation_counts.tsv.gz',float_format='%.10g')
    write(pd.DataFrame(notes,columns=GROUP+['minimum']),TAB/'atlas_scarce.tsv')
    v=a[(a.quantity=='gap')&a.source.eq('all')&a.class_name.isin(['both','opposed'])]
    print(v.pivot(index=['category','mode'],columns=['class_name','arm'],values='value').round(2).to_string())
    print(a.query("quantity=='gap' and mode=='same_nucleus' and category=='Granule' and class_name=='both'")[
        ['source','arm','n_min','value','lo','hi']].round(2).to_string(index=False),flush=True)


if __name__=='__main__':
    summarize(collect())
