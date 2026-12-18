# reviews/dyads/direct.py
"""Read original BigWigs and compute direct differences at every position in the chosen regions."""
from common import *
import contextlib
import pyBigWig
import argparse
import time

HERE=Path(__file__).resolve().parent
BASE=R/'investigations/dyads/results'
RUN=W/'retained/dyads/direct'
META=read(R/'manifests/evoc_samples.tsv')
ALIAS=['mc','hmc']
SPLITS=['adult_batch','adult_shared','adult_sex']


def panels():
    g=read(OUT/'genes.tsv.gz')
    for name in ['atac','ub','ring']:
        x=pd.read_parquet(W/f'retained/spatial/{name}.parquet')
        for direction in ['gain','loss'] if name=='atac' else ['gain']:
            t=x[x.selected&x.direction.eq(direction)]
            yield name+'_'+direction,t
    yield 'genes',g[g.clean]


def coefs():
    out={}
    t=META[META.stage.eq('adult')]
    for name,col,groups in [('adult_batch','batch',[1,2]),('adult_sex','sex',['male','female']),
                            ('adult_shared',None,[1,2])]:
        indices=[]
        for a in groups:
            z=t if not col else t[t[col].eq(a)]
            mut=z[z.condition.eq('mutant')].index.to_numpy()
            wt=z[z.condition.eq('control')].index.to_numpy()
            assert len(mut)==len(wt)>0
            indices.append((mut,wt))
        out[name]=indices
    return out


def evaluate(x,idx):
    # Rates per site are already percentage points. Cross the two usage directions.
    a,b=[x[:,m,:].mean(axis=1)-x[:,c,:].mean(axis=1) for m,c in idx]
    s=.5*(a[:,0]*b[:,1]+a[:,1]*b[:,0])
    loc=.5*(a[:,0].mean()*b[:,1].mean()+a[:,1].mean()*b[:,0].mean())
    r={'site':s.mean(),'locus':loc,'within':s.mean()-loc}
    if len(x)>1:
        other=(b.sum(axis=0)-b)/(len(x)-1)
        r['other']=(.5*(a[:,0]*other[:,1]+a[:,1]*other[:,0])).mean()
    return r


def process(chrom,handles,groups,split):
    file=RUN/f'{chrom}.tsv.gz'
    start=time.monotonic()
    records=[]
    for panel,x in groups:
        z=x[x.chrom.eq(chrom)].sort_values('start' if panel=='genes' else 'center')
        for j,row in enumerate(z.itertuples()):
            l,h=(int(row.start),int(row.end)) if panel=='genes' else (int(row.center)-2000,int(row.center)+2001)
            # Start with the observed positions in the first track. Query all
            # other tracks at these positions, avoiding a dense chromosome vector.
            base=handles[0].intervals(chrom,l,h)
            if not base:
                assert panel=='genes'
                continue
            p=np.array([v[0] for v in base])
            assert p.min()>=l and p.max()<h
            if h-l<=5000:
                keep=np.stack([w.values(chrom,l,h,numpy=True)[p-l] for w in handles],axis=1)
            else:
                keep=np.full((len(base),len(handles)),np.nan)
                for k,w in enumerate(handles):
                    arr=np.array(w.intervals(chrom,l,h) or [])
                    if arr.size:
                        assert (arr[:,1]-arr[:,0]==1).all()
                        _,idx,ix=np.intersect1d(p,arr[:,0],assume_unique=True,return_indices=True)
                        keep[idx,k]=arr[ix,2]
            ok=np.isfinite(keep).all(axis=1)
            pp=p[ok]
            values=np.rint(keep[ok].astype(float)*1000).reshape((-1,len(META),2))/10
            if panel=='genes':
                if len(values)<20:continue
                windows={'body':values}
            else:
                d=np.abs(pp-row.center)
                windows={'core':values[d<=200],'flank':values[d>500]}
                assert len(windows['core'])==row.n_core and len(windows['flank'])==row.n_flank
            for zone,a in windows.items():
                rec=dict(panel=panel,chrom=chrom,start=l,end=h,window=zone,n=len(a))
                for method,idx in split.items():
                    for metric,val in evaluate(a,idx).items():rec[method+'_'+metric]=val
                records.append(rec)
        print(chrom,panel,len(z),len(records),'elapsed',round(time.monotonic()-start,1),flush=True)
    df=pd.DataFrame(records)
    temp=file.with_suffix('.partial.gz')
    write(df,temp,float_format='%.14g')
    temp.replace(file)
    file.with_suffix('.sha256').write_text(hash_file(file)+'\n')


def validate():
    d=read(BASE/'fractions_products.tsv.gz')
    rows=[]
    q=[]
    for chrom in AUTO:
        f=RUN/f'{chrom}.tsv.gz'
        assert f.with_suffix('.sha256').read_text().strip()==hash_file(f)
        t=read(f)
        assert t.chrom.eq(chrom).all()
        q.append(t)
    all_sites=pd.concat(q,ignore_index=True)
    for (panel,window),g in all_sites.groupby(['panel','window']):
        for series,t in [('all',g),('multi',g[g.n>=2])]:
            for method in SPLITS:
                for metric in ['site','locus','within']+(['other'] if series=='multi' else []):
                    v=d[(d.panel==panel)&(d.window==window)&(d.series==series)&(d.split==method)&(d.component==metric)]
                    assert len(v)==1 and v.n.iloc[0]==len(t) and v.n_site.iloc[0]==t.n.sum()
                    a=t[method+'_'+metric]
                    assert np.isfinite(a).all()
                    b=v.MH.iloc[0]
                    rows.append(dict(panel=panel,window=window,series=series,split=method,component=metric,
                                     n=len(t),n_site=t.n.sum(),direct=a.mean(),table=b,error=a.mean()-b))
    x=pd.DataFrame(rows)
    write(x,HERE/'product_check.tsv')
    print(x.groupby(['panel','window']).error.agg(['min','max']),flush=True)
    np.testing.assert_allclose(x.direct,x.table,rtol=1.e-8,atol=1.e-7)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--resume',action='store_true')
    a=p.parse_args()
    RUN.mkdir(parents=True,exist_ok=True)
    sets=list(panels())
    split=coefs()
    with contextlib.ExitStack() as ctx:
        handles=[ctx.enter_context(pyBigWig.open(str(P/getattr(row,k)))) for row in META.itertuples() for k in ALIAS]
        for chrom in AUTO[::-1]:
            f=RUN/f'{chrom}.tsv.gz'
            if a.resume and f.is_file() and f.with_suffix('.sha256').is_file():
                assert f.with_suffix('.sha256').read_text().strip()==hash_file(f)
                print(chrom,'verified',flush=True)
            else:process(chrom,handles,sets,split)
    validate()
