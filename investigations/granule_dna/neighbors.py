# investigations/granule_dna/neighbors.py
"""Does the within-window TET score association differ across the earlier ages?"""
from compare import *
from grid import pref
import slopes

OUTCOMES=['P7_T','P7_M','P21_T','P21_M','P7_H','P21_H','development_T','development_M','development_H']


def direct(p,y,group):
    # Direct calculation using group means from the pandas aggregate.
    df=pd.DataFrame(np.column_stack([p,y]))
    means=df.groupby(group).transform('mean')
    wt=1/df[0].groupby(group).transform('size').to_numpy()
    delta=(df-means).to_numpy()*np.sqrt(wt)[:,None]
    k=[pref.LABELS.index(q) for q in slopes.MODELS['common']]
    return np.linalg.lstsq(delta[:,k],delta[:,slopes.PN:],rcond=None)[0]


def analyze(tag):
    a=source(tag,'main')
    counts=a['counts'].sum(2,dtype='i8')
    n=counts.sum(2)
    z=np.divide(100*counts[...,1],n,out=np.full(n.shape,np.nan),where=n>0)
    h0=z[:,0]-z[:,1];h1=z[:,2]-z[:,3]
    y=np.column_stack([z,h0,h1,z[:,2]-z[:,0],z[:,3]-z[:,1],h1-h0])
    code=a['code']
    profiles=pref.load()[2][0]
    assert (code>=0).all()
    x=profiles[code]
    labels=a['chrom'].astype('i8')*10**9+a['region'].astype('i8')
    assert np.all(np.diff(labels)>=0)
    outlines=[]
    values=defaultdict(dict)
    rules=[('dyad1',n.min(1)>=1),('paired1',a['counts'].sum(-1).min((1,2))>=1)]
    if tag=='all':rules.append(('dyad3',n.min(1)>=3))
    for spec,m in rules:
        ok=np.where(m)[0]
        ix,size=slopes.blocks(labels[ok])
        keep=ok[np.repeat(size>=2,size)]
        for s in SPLITS:
            groups=populations(a,s)
            for name in ['gain','loss','gain_KR','gain_Aclow']:
                loc=keep[groups[name][keep]]
                nregions=len(np.unique(labels[loc]))
                meta=dict(rule=spec,group=name,split=s,n=len(loc),tiles=nregions)
                ch=a['chrom'][loc]
                support=len(np.unique(ch))==19 and nregions>=75
                outlines.append(dict(**meta,support=support))
                if not support:continue
                regions=labels[loc]
                mats=np.stack([slopes.matrix(x[loc[ch==i]],y[loc[ch==i]],regions[ch==i]) for i in range(1,20)])
                batch=jack(mats)
                np.testing.assert_allclose(batch[0,slopes.PN,slopes.PN],nregions,atol=1.e-5)
                fits={(method,k):v for method,k,v in slopes.fit(batch,which=['common'])}
                if name=='gain' and s=='11':
                    fit0=direct(x[loc],y[loc],regions)
                    np.testing.assert_allclose(fit0,np.stack([fits['common',k][0] for k in slopes.MODELS['common']]),atol=1.e-7)
                    print('grouped direct regression verified',meta,flush=True)
                for (method,k),obs in fits.items():
                    np.testing.assert_allclose(obs[:,0]-obs[:,1],obs[:,4],atol=1.e-8)
                    np.testing.assert_allclose(obs[:,2]-obs[:,3],obs[:,5],atol=1.e-8)
                    values[spec,name,method,k][s]=obs
    for key in list(values):
        rule,group,method,k=key
        if group!='gain':continue
        other=values.get((rule,'loss',method,k),{})
        values[rule,'gain_minus_loss',method,k]={s:values[key][s]-other[s] for s in other if s in values[key]}
    output=[]
    for (rule,group,method,coef),blocks in values.items():
        if len(blocks)!=4:continue
        point=np.mean(list(blocks.values()),axis=0)
        hw=student.ppf(.975,18)*np.sqrt(18)*point[1:].std(axis=0)
        for i,field in enumerate(OUTCOMES):
            estimate=point[0,i]
            output.append(dict(rule=rule,group=group,method=method,term=coef,endpoint=field,value=estimate,
                       lo=estimate-hw[i],hi=estimate+hw[i],**{'screen'+s:blocks[s][0,i] for s in SPLITS}))
    out=pd.DataFrame(output)
    write(out,TAB/tag/'neighbors.tsv.gz')
    write(pd.DataFrame(outlines),TAB/tag/'neighbors_support.tsv')
    print(out.query("method=='common' and term in ['TM','A']").pivot(
           index=['rule','group','term'],columns='endpoint',values='value').round(3).to_string())


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('tag',choices=STAGES)
    analyze(p.parse_args().tag)
