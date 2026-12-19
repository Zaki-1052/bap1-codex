# investigations/nanopore/rank_check.py
"""A rank restriction for strand- and sequence-specific but location-invariant affine measurement."""
from argparse import ArgumentParser
from time import monotonic
from data import np,pd,read,write,hash_file,verify,profiles,TAB,KEEP,AUTO
from design import predictor,read_chrom,sites,safe_ratio,MICE
from regions import SPLITS
from summarize import interval
from bounded import limit

GROUP=['quiet','M_rich','H_minus','H_plus']+[f'{k}_{arm}' for k in SPLITS for arm in ['gain','loss']]
BASES=['reported','valid']
AXES=['Tmean','Hmean','dH','dT']
COLUMNS=['n']+[prefix+'_'+key for prefix in BASES for key in AXES]
ROLES=np.array([[(i+step*j)%5 for j in range(5)] for i in range(5) for step in [1,-1]])
assert all(sorted(row)==list(range(5)) for row in ROLES)


def levels(counts,denominator):
    v=counts.astype('f8')
    d=v.sum(axis=2) if denominator=='reported' else v[:,:,:3].sum(axis=2)
    t=safe_ratio(v[:,:,0]+v[:,:,1],d)
    h=safe_ratio(v[:,:,0],d)
    return np.column_stack([t.mean(1),h.mean(1),h[:,0]-h[:,1],t[:,0]-t[:,1]])


def collect():
    root=KEEP/'rank'
    root.mkdir(exist_ok=True)
    inventory=[]
    for c in AUTO:
        t=monotonic()
        d=read_chrom(c)
        g=d['region']
        age=np.stack([d['groups'][arm,k][g] for k in SPLITS for arm in ['gain','loss']])
        outside=~age.any(axis=0)
        valid=[levels(d['mouse'][:,j],'valid') for j in [0,1]]
        allrows=[levels(d['mouse'][:,j],'reported') for j in [0,1]]
        summaries=np.zeros((2,2,len(GROUP),4096,len(COLUMNS)))
        for j in range(2):
            other_t,other_h,other_gap,_=valid[1-j].T
            quiet=other_t<=.20
            methyl=(other_t>=.80)&(other_h<=.05)
            rich=(other_h>=.15)&~quiet&~methyl
            anchors=np.stack([quiet,methyl,rich&(other_gap<=-.10),rich&(other_gap>=.10)])&outside
            assert np.max(anchors.sum(axis=0))==1
            rows=np.column_stack([np.ones(len(g)),allrows[j],valid[j]])
            for hi,threshold in enumerate([5,1]):
                included=sites(d,d['minimum']>=threshold)
                for k,mask in enumerate([*anchors,*age]):
                    ok=included&mask
                    code=d['words'][ok]
                    summaries[j,hi,k]=np.column_stack([np.bincount(code,weights=x,minlength=4096)
                                                         for x in rows[ok].T])
        out=root/f'{c}.npz'
        limit(20*2**20)
        assert summaries.nbytes<20*2**20
        np.savez_compressed(out,summary=summaries,groups=GROUP,columns=COLUMNS)
        assert out.stat().st_size<20*2**20
        with np.load(out) as f:np.testing.assert_array_equal(f['summary'],summaries)
        inventory.append(dict(chrom=c,bytes=out.stat().st_size,sha256=hash_file(out)))
        print(c,inventory[-1],round(monotonic()-t,1),flush=True)
        del d
    write(pd.DataFrame(inventory),TAB/'rank_files.tsv')


def determinant(matrix,last):
    """Expand a 4 × 4 determinant along its final row. Avoid dividing by noisy single-word minors."""
    assert matrix.shape[-2:]==(3,4)
    cof=np.stack([(-1 if j%2==0 else 1)*np.linalg.det(np.delete(matrix,j,axis=-1))
                  for j in range(4)],axis=-1)
    return np.sum(cof*last,axis=-1),cof[...,3]


def validate():
    rng=np.random.default_rng(552470)
    n=2500
    # Let each exact word have its own arbitrary affine map of three latent variables to four outputs.
    a=rng.normal(size=(n,3,4))
    u=rng.normal(size=(n,1,4))
    means=u+rng.normal(size=(n,6,3))@a
    matrix=means[:,1:4]-means[:,0:1]
    gap=means[:,4]-means[:,5]
    numerator,den=determinant(matrix,gap)
    np.testing.assert_allclose(numerator,0.,atol=1.e-9)
    truth=rng.normal(size=n)
    gap[:,-1]+=truth
    numerator,_=determinant(matrix,gap)
    np.testing.assert_allclose(numerator,den*truth,atol=1.e-9)
    np.testing.assert_allclose(numerator,np.linalg.det(np.concatenate([matrix,gap[:,None]],axis=1)),atol=1.e-9)
    print(n,'synthetic word-specific maps verified',flush=True)


def single(summary,classes):
    # The reference groups are drawn from four distinct chromosome folds.
    n=summary[:,:,:,0]
    mu=safe_ratio(summary[:,:,:,1:],n[...,None])
    anchors=mu[ROLES[:,:4],np.arange(4)[None,:]]
    count=n[ROLES[:,:4],np.arange(4)[None,:]]
    qualified=count.min(axis=1)>=5
    ref=(anchors[:,1:]-anchors[:,0:1]).transpose(0,2,1,3)
    for split_index,split in enumerate(SPLITS):
        roles=ROLES[:,-1]
        start=4+2*split_index
        gap=mu[roles,start]-mu[roles,start+1]
        weight=np.minimum(n[roles,start],n[roles,start+1])*qualified
        for j,name in enumerate(BASES):
            col=slice(j*4,j*4+4)
            num,den=determinant(ref[:,:,:,col],gap[:,:,col])
            for group,(choose,direction) in classes.items():
                w=weight*choose[None,:]
                mass=w.sum()
                assert mass>0
                nw=np.sum(w*direction*num)
                dw=np.sum(w*den)
                abs_dw=np.sum(w*np.abs(den))
                if dw<=0:raise ValueError(('unstable reference orientation',dw,group,name))
                yield dict(split=split,group=group,base=name,weight=mass/len(ROLES),
                           contexts=np.count_nonzero(w.sum(axis=0)),numerator=nw/mass,denominator=dw/mass,
                           signed_fraction=dw/abs_dw,positive_fraction=(w*(den>0)).sum()/mass,
                           measured_gap=100*np.sum(w*direction*gap[:,:,j*4+3])/mass,
                           weighted_gap=100*np.sum(w*direction*gap[:,:,j*4+3]*den)/dw,
                           residual=100*nw/dw)


def run():
    validate()
    prof=profiles()
    x=predictor(prof,np.arange(4096),'strand')
    a,t=x[:,0],x[:,2]
    hi=np.sign(a)
    classes={'both':((abs(a)>=1)&(hi*t>=.5),hi),'opposed':((abs(a)>=1)&(hi*t<=-.5),hi),
             'A':(abs(a)>=1,hi),'TM':(abs(t)>=1,np.sign(t)),'reference_plus':(np.ones(len(x),bool),np.ones(len(x)))}
    entries=[]
    for c in AUTO:
        path=verify(KEEP/'rank'/f'{c}.npz',TAB/'rank_files.tsv','chrom',value=c)
        with np.load(path) as f:
            assert f['groups'].tolist()==GROUP and f['columns'].tolist()==COLUMNS
            entries.append(f['summary'])
    d=np.stack(entries)
    del entries
    folds=np.arange(19)%5
    rows=[]
    for j,sample in enumerate(MICE):
        for h,threshold in enumerate([5,1]):
            started=monotonic()
            point=d[:,j,h]
            full=np.stack([point[folds==k].sum(0) for k in range(5)])
            for omitted in range(20):
                estimate=full.copy()
                if omitted:
                    estimate[folds[omitted-1]]-=point[omitted-1]
                assert np.all(estimate[:,:,:,0]>=0)
                rows.extend(dict(sample=sample,threshold=threshold,omit=omitted,**v) for v in single(estimate,classes))
            print(sample,threshold,len(rows),round(monotonic()-started,2),flush=True)
    data=pd.DataFrame(rows)
    write(data,TAB/'rank_omissions.tsv.gz',float_format='%.12g')


def summarize():
    d=read(TAB/'rank_omissions.tsv.gz',dtype={'split':str})
    out=[]
    for (threshold,group,base),part in d.groupby(['threshold','group','base']):
        idx=pd.MultiIndex.from_product([MICE,SPLITS,np.arange(20)])
        fields=['measured_gap','weighted_gap','residual','numerator','denominator','positive_fraction','signed_fraction']
        frame=part.set_index(['sample','split','omit']).reindex(idx)
        assert frame.notna().all().all()
        y=frame[fields].values.reshape(2,4,20,-1)
        for sample,z in zip([*MICE,'mice'],[y[0],y[1],y.mean(0)]):
            stats=interval(z)
            for j,field in enumerate(fields):
                out.append(dict(sample=sample,threshold=threshold,group=group,base=base,metric=field,
                                **{k:v[j] for k,v in stats.items()}))
    z=pd.DataFrame(out)
    write(z,TAB/'rank_check.tsv',float_format='%.10g')
    print(z[z['sample'].eq('mice')].pivot(index=['threshold','base','group'],columns='metric',values='value').round(5).to_string())


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('mode',choices=['all','compute','summarize','validate'])
    args=p.parse_args()
    if args.mode=='validate':validate()
    else:
        if args.mode=='all':collect()
        if args.mode!='summarize':run()
        summarize()
