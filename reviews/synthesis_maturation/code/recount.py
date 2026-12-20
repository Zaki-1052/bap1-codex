# reviews/synthesis_maturation/code/recount.py
"""Cross-check the published profiles via direct means, original screen labels and independent weighting."""
from model import *
from independent import HENAMES
def run():
    q=par(KEEP/'verification.parquet')
    w=par(KEEP/'verification_weights.parquet')
    old=read(OUT/'cg_levels.tsv')
    old=old[old.panel.eq('raw_U')].set_index(['support','arm','assignment','band'])
    results=[]
    sums=[]
    age=[]
    err=[]
    for key,u in q.groupby('source'):
        extra=HENAMES if key=='he' else SOURCES[1:7] if key=='c7_depth5' else []
        ref=AGES+['Granule']+extra
        common=u.groupby('row').size()
        y=u[u.row.isin(common[common==3].index)]
        assert not y.duplicated(['row','band']).any()
        for (assignment,g),v in w[w.row.isin(y.row)].groupby(['assignment','arm']):
            e,s,sex=int(assignment[1]),int(assignment[2]),assignment[3]
            j=int(sex=='M')*2
            names=['P12_C','P12_M','adult_C','adult_M']+ref
            fields=[f'T{i}' for i in [2-e+j,6-e+j,10-s+j,14-s+j]]+ref
            for z in BANDS:
                tab=v.merge(y[y.band==z],on='row',validate='one_to_one')
                assert len(tab)==len(v)
                zero=tab[fields].to_numpy()
                weights=tab.weight.to_numpy()
                vals=weights@zero/weights.sum()
                if key!='he':
                    expected=old.loc[(key,g,assignment,z),names].values.astype(float)
                    err.extend(np.abs(vals-expected))
                else:
                    meta=dict(assignment=assignment,arm=g,band=z)
                    results.append(dict(**meta,n=len(v),raw_mass=weights.sum(),**dict(zip(names,vals))))
                    weighted=tab[fields].mul(tab.weight,axis=0)
                    weighted['weight']=weights
                    summed=weighted.groupby(tab.chrom).sum().reindex(np.arange(1,20),fill_value=0)
                    summed.columns=names+['weight']
                    for ch,row in summed.iterrows():
                        sums.append(dict(**meta,chrom=ch,**row.to_dict()))
    print(len(err),'direct mean checks, largest deviation',max(err))
    assert len(err)==8*3*2*(7+13) and max(err)<1.e-5
    t=write(results,'extended_levels.tsv')
    table=write(sums,'extended_sums.tsv.gz')
    labels=['P12_C','P12_M','adult_C','adult_M']+AGES+['Granule']+HENAMES
    # Separate implementation. Broadening the age range by adding individual older mice.
    x=np.vstack([np.ones(19),np.random.default_rng(SEED).multinomial(19,np.full(19,1/19),size=REPS)])
    cube=[]
    for sc,a in table.groupby('assignment'):
        scores=[]
        for g in ['KR','Ac']:
            for band in BANDS:
                y=a[a.arm.eq(g)&a.band.eq(band)].sort_values('chrom')
                v=x@y[labels].to_numpy()
                scores.append(v/(x@y[['weight']].to_numpy()))
        cube.append(np.stack(scores,axis=1))
    s=np.stack(cube)
    # Six ordered bands are KR core, middle, outer and then Ac core, middle, outer.
    d=(s[:,:,3]-s[:,:,5])-(s[:,:,0]-s[:,:,2])
    res=d[:,:,3]-d[:,:,2]
    age_refs=d[:,:,[0,2,4,5,6,7,8,9,10]]
    stats={t:d[:,:,j] for j,t in enumerate(labels)}
    stats['adult_effect']=res
    stats['maximum_exchange']=np.ptp(age_refs,axis=2)
    stats['excess']=res-stats['maximum_exchange']
    for tag,v in stats.items():
        mean=v.mean(axis=0)
        lo,hi=np.quantile(mean[1:],[.025,.975])
        age.append(dict(profile=tag,mean=mean[0],lo=lo,hi=hi))
    print(write(age,'extended_bounds.tsv').round(3).to_string(index=False))
    print(t.groupby('arm').agg({'n':'min','raw_mass':'min'}))
if __name__=='__main__':run()
