# investigations/nanopore/moments.py
"""Sufficient statistics for ordinary, decomposed and modified-mass-weighted linear associations."""
import argparse
from time import monotonic
from data import np,pd,AUTO,TAB,KEEP,read,write,hash_file,profiles,verify,LABELS
from design import (MICE,TECH,LAB,MAIN,KEY,CHANNELS,Design,safe_ratio,measurements,response_sources,
                    predictor,read_chrom,support,sites)
from regions import SETS
from fetch import disk

METRICS=CHANNELS+['amount','composition','share']
WEIGHTED='share_weighted'
VERSIONS={'core':['primary','positive'],'laboratory':['lab_full','visible'],
          'support':['min1','min10','mod5','full_context','full_tile','lower_gc'],
          'specificity':['shifted','site_weights','no_extra','limit_free','geometric','palindrome','uninverted']}
CLASSES=['dyad','strand']
IDENT=['version','kind','group','split','sample']
H=METRICS.index('H')
T=METRICS.index('T')
A=METRICS.index('amount')
C=METRICS.index('composition')
S=METRICS.index('share')


def terms(design,response,allow_share=False):
    """Return regression and decomposition cross-products without introducing H/T for empty dyads."""
    x=design.x
    y=response
    assert len(x)==len(y)
    if design.kind=='dyad':
        if response.ndim==3:
            assert response.shape[1]==2 and np.all(response[:,:,4]>0)
            y=response.mean(axis=1)
        t,h=y[:,T],y[:,H]
        tile_t=design.reduce(t)
        tile_h=design.reduce(h)
        contribution=t*np.repeat(safe_ratio(tile_h,tile_t),design.n)
        comp=h-contribution
        assert np.max(np.abs(design.reduce(comp)))<1.e-10
        if allow_share:
            assert np.min(t)>0
            share=h/t
        else:share=np.zeros_like(t)
        # Weight by the fraction of modified calls. Center predictors within each tile again.
        mu=safe_ratio(design.reduce(x*t[:,None]),tile_t[:,None])
        tx=(x-np.repeat(mu,design.n,axis=0))*(design.weight*t)[:,None]
        weight=t
        direct=safe_ratio(h,t)
    else:
        assert y.ndim==3 and y.shape[1]==2 and np.all(y[:,:,4]>0)
        p,q=y[:,0,:],y[:,1,:]
        y=p-q
        t0,t1=p[:,T],q[:,T]
        s=safe_ratio(p[:,H]+q[:,H],t0+t1)
        contribution=y[:,T]*s
        comp=y[:,H]-contribution
        weight=safe_ratio(2*t0*t1,t0+t1)
        direct=safe_ratio(p[:,H],t0)-safe_ratio(q[:,H],t1)
        np.testing.assert_allclose(comp,weight*direct,atol=1.e-12)
        if allow_share:
            assert min(np.min(t0),np.min(t1))>0
            share=direct
        else:share=np.zeros_like(weight)
        tx=design.weighted_x*weight[:,None]
    np.testing.assert_allclose(y[:,T],y[:,1]+y[:,H]+y[:,3],atol=1.e-12)
    out=np.column_stack([y,contribution,comp,share])
    assert np.isfinite(out).all()
    cross=design.weighted_x.T@out
    np.testing.assert_allclose(cross[:,C],tx.T@direct,atol=1.e-8)
    np.testing.assert_allclose(cross[:,A]+cross[:,C],cross[:,H],atol=1.e-8)
    tcov=tx.T@x
    np.testing.assert_allclose(tcov,tcov.T,atol=1.e-7)
    result=dict(cov=design.cov,cross=cross,tcov=tcov,xsum=design.xsum,ysum=design.weight@out,
                total=np.array([design.weight.sum(),design.weight@weight,design.weight@(weight*direct)]))
    return result


def coverage(chrom,d,profile):
    """Report attrition with all candidate tiles retained in the denominators."""
    g=d['region']
    filters={'full':np.ones(len(g),bool),'exact':d['exact'],'visible':d['visible'],
             'covered':d['minimum']>=1,'primary':d['minimum']>=5,'min10':d['minimum']>=10,
             'positive':support(d,'positive',profile),'mod5':support(d,'mod5',profile)}
    counts={key:np.bincount(g[m],minlength=len(d['start'])) for key,m in filters.items()}
    rows=[]
    for (group,key),mask in d['groups'].items():
        n0=counts['full'][mask]
        for label,freq in counts.items():
            n=freq[mask]
            if label=='full':assert np.min(n,initial=5)>=5
            rows.append(dict(chrom=chrom,group=group,split=key,stage=label,
                             base_tiles=len(n0),base_dyads=n0.sum(),dyads=n.sum(),present=(n>0).sum(),
                             tiles2=(n>=2).sum(),dyads2=n[n>=2].sum(),tiles5=(n>=5).sum(),
                             complete=(n==n0).sum(),one=(n==1).sum()))
    return rows


def selections(version):
    if version in ['primary','positive']: return SETS
    allowed=MAIN if version in ['lab_full','visible'] else KEY
    return [(a,k) for a,k in SETS if a in allowed]


def measures(version):
    if version=='primary':return MICE+TECH+LAB
    if version in ['lab_full','visible']:return LAB
    return MICE


def by_chrom(chrom,d,profile,versions):
    meta=[]
    matrices=[]
    for version in versions:
        t=monotonic()
        subset=sites(d,support(d,version,profile))
        codes=d['shift'] if version=='shifted' else d['words']
        for group,key in selections(version):
            idx=np.flatnonzero(subset&d['groups'][group,key][d['region']])
            if not idx.size:continue
            unit=d['region'][idx]
            words=codes[idx]
            kinds=['dyad'] if version in ['lab_full','visible','palindrome','geometric'] else CLASSES
            designs={kind:Design(kind,predictor(profile,words,kind,version),unit,version=='site_weights')
                     for kind in kinds}
            for name,y in response_sources(d,idx,key,measures(version)):
                for kind,design in designs.items():
                    if name in LAB and kind=='strand':continue
                    stats=terms(design,y,version in ['positive','mod5'])
                    meta.append(dict(chrom=chrom,version=version,kind=kind,group=group,split=key,sample=name,
                                     dyads=len(idx),tiles=design.units))
                    matrices.append(stats)
            del designs
        print(chrom,version,len(meta),round(monotonic()-t,2),'seconds',flush=True)
    return pd.DataFrame(meta),{k:np.stack([s[k] for s in matrices]) for k in matrices[0]}


def save(chrom,stage,meta,values,guard=disk):
    assert not meta.duplicated(IDENT).any() and set(meta.chrom)=={chrom}
    directory=KEEP/'moments'/stage
    directory.mkdir(parents=True,exist_ok=True)
    dest=directory/f'{chrom}.npz'
    index=dest.with_suffix('.tsv')
    write(meta,index)
    guard(20*2**20)
    np.savez_compressed(dest,**values,labels=LABELS,metrics=METRICS)
    with np.load(dest) as f:
        for k,z in values.items():np.testing.assert_array_equal(f[k],z)
    return dict(chrom=chrom,n=len(meta),bytes=dest.stat().st_size,sha256=hash_file(dest),index=hash_file(index))


def load(stage,chrom):
    path=KEEP/'moments'/stage/f'{chrom}.npz'
    manifest=TAB/(stage+'_moments.tsv')
    verify(path,manifest,'chrom',value=chrom)
    meta=read(verify(path.with_suffix('.tsv'),manifest,'chrom',field='index',value=chrom),dtype={'split':str})
    with np.load(path) as f:
        assert f['labels'].tolist()==LABELS and f['metrics'].tolist()==METRICS
        stats={k:f[k] for k in f if k not in ['labels','metrics']}
    assert all(len(a)==len(meta) for a in stats.values())
    return meta,stats


def run(stage):
    out=[]
    positions=[]
    profile=profiles()
    for chrom in AUTO:
        t=monotonic()
        d=read_chrom(chrom)
        if stage=='core':positions.extend(coverage(chrom,d,profile))
        names,stats=by_chrom(chrom,d,profile,VERSIONS[stage])
        out.append(save(chrom,stage,names,stats))
        print(chrom,'done',out[-1],round(monotonic()-t,1),flush=True)
        del d,names,stats
    write(pd.DataFrame(out),TAB/(stage+'_moments.tsv'))
    if stage=='core':
        z=pd.DataFrame(positions)
        write(z,TAB/'coverage_chrom.tsv.gz')
        z=z.groupby(['group','split','stage'],as_index=False,sort=False).sum(numeric_only=True)
        write(z,TAB/'coverage.tsv')
        print(z[z.group.eq('all')].to_string(index=False))


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('stage',choices=VERSIONS)
    run(parser.parse_args().stage)
