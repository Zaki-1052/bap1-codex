# investigations/progression/data.py
"""Assemble complete CG dyads for matched comparisons across ages."""
from measure import *
import pyarrow as pa
from itertools import product

HERE=Path(__file__).resolve().parent
TAB=HERE/'results'
pa.set_cpu_count(1)
pa.set_io_thread_count(1)
TAGS=['yc','ym','ac','am']
AGE=['P12','adult']
METRICS=['mc','hmc','total','share']
META=qc_samples()
assert META.stage.tolist()==['P12']*8+['adult']*8
assert META.condition.tolist()==(['control']*4+['mutant']*4)*2
assert META.sex.tolist()==(['female']*2+['male']*2)*4
assert META.batch.to_list()==[3]*8+[1,2]*4
assert META.sample_id.iloc[:8].str[-1].to_list()==['1','2']*4


def inputs(panel):
    needed=COLUMNS+['ncg','nref','clean',*ecolumns()]
    if panel=='genes':
        t=fetch('genes',columns=needed+['gene_id','name','strand','in_evoC','overlapping_gene','cre','ensembl'])
        t['id']=t.gene_id
    elif panel=='long':
        g=HERE.parent/'long_genes/results'
        keep=read(g/'lab100_forecast_mean_ridge_prediction.tsv.gz')
        x=read(g/'intervals.tsv.gz')
        d=read(g/'genes.tsv.gz')
        t=d.loc[d.gid.isin(keep.gid),['gid',*COLUMNS,'name']].merge(x,on='gid',validate='one_to_one')
        assert len(t)==len(keep)==1511
        t['id']=t.gid
        t['clean']=True
    elif panel=='grid':
        t=pd.read_parquet(W/'retained/contacts/multi25.parquet',columns=needed,use_threads=False)
        t['id']=t.chrom+'_'+t.start.astype(str)
    elif panel in ['ub','ac','me3','atac','ring']:
        t=fetch(panel,'near',columns=needed+['source_row','direction'])
        t['id']=panel+'_'+t.source_row.astype(str)
    else:raise ValueError(panel)
    assert t.id.is_unique and t.chrom.isin(AUTO).all()
    t['length']=t.end-t.start
    m=cgrates(t).reshape(len(t),16,2)*100
    assert np.isfinite(m[t.ncg.gt(0)]).all() and np.isnan(m[t.ncg.eq(0)]).all()
    assert np.nanmax(m.sum(axis=2))<100.11 and np.nanmin(m)>=0
    return t,m


def populations(panel,t):
    if panel=='long':yield 'long',t.clean.to_numpy()
    elif panel=='genes':
        main=t.clean&t.ncg.ge(20)
        for name,q in [('genes',main),('genes_all',~t.cre&t.ncg.ge(1)),('genes_single',main&~t.overlapping_gene),
                       ('genes_10_50',main&t.length.between(10000,49999)),
                       ('genes_100',main&t.length.ge(100000)),('genes_short',main&t.length.lt(10000))]:
            yield name,q.to_numpy()
    elif panel=='grid':
        yield 'grid',(t.clean&t.ncg.ge(20)).to_numpy()
        yield 'grid_100cg',(t.clean&t.ncg.ge(100)).to_numpy()
    else:
        ok=t.clean&t.ncg.ge(4)
        yield panel,ok.to_numpy()
        for k in ['gain','loss','other']:
            yield panel+'_'+k,(ok&t.direction.eq(k)).to_numpy()


def measures(m):
    # Percentages. The first three outputs are independent of share eligibility.
    assert np.isfinite(m).all()
    s=m.sum(axis=2)
    good=s.min(axis=1)>=20
    for k,z in zip(METRICS[:3],[m[:,:,0],m[:,:,1],s]):
        yield k,z,np.ones(len(z),bool)
    yield 'share',100*m[good,:,1]/s[good],good


def as_four(v):
    return v.reshape(len(v),4,4)


def contrast_columns(v):
    group=as_four(v)
    yc,ym,ac,am=group.mean(axis=2).T
    mean=np.array([yc,ym,ac,am]).T
    y=ym-yc
    a=am-ac
    b1=group[:,:,::2].mean(axis=2)
    b2=group[:,:,1::2].mean(axis=2)
    result=dict(zip(TAGS,mean.T))
    result.update(y=y,a=a,D=ac-yc,U=am-ym,interaction=a-y,
                  B1=b1[:,3]-b1[:,2],B2=b2[:,3]-b2[:,2],
                  ctrl_batch=b2[:,2]-b1[:,2],mut_batch=b2[:,3]-b1[:,3],
                  batch=(b2[:,2]+b2[:,3]-b1[:,2]-b1[:,3])/2,
                  sex=(group[:,2:,2:].mean(axis=(1,2))-group[:,2:,:2].mean(axis=(1,2))))
    assert np.allclose((result['B1']+result['B2'])*.5,result['a'])
    assert np.allclose(result['interaction'],result['U']-result['D'])
    return pd.DataFrame(result)
