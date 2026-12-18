# investigations/fragments/contrasts.py
"""Replicate-level contrasts across external state and age groups in raw fragments, with separate batch controls."""
from recount import *
import sys
sys.path.insert(0,str(R/'investigations/development/code'))
from external_contrasts import test,compare

GP='GCP_postnatal'
D7,M7='GC_diff_P4P7','GC_mature_P4P7'
D14,M14,M63='GC_diff_P14','GC_mature_P14','GC_mature_P63'
TEMPORAL=[GP,D7,M7,D14,M14,M63]
CONTRASTS=[('FrankLate','FrankEarly'),('FrankLateBoth','FrankEarlyBoth'),
           (M63,M14),(M14,D14),(M63,D14),(M63,GP),(M7,GP),(D7,GP),(M7,D7),(M14,M7),(M63,M7),
           (D14,D7),(M14,GP),(D14,GP),(M63,D7),('loss','other'),('gain','other'),('loss','gain')]

def indices(p):
    f=pd.read_parquet(FD/'anchors.parquet')
    x=pd.read_parquet(LD/'anchors.parquet')
    a=pd.read_parquet(SP/'atac.parquet')
    groups={}
    for label,t in [('frank',f),('lineage',x),('atac',a)]:
        indices=p.index[p.source.eq(label)].to_numpy()
        assert np.array_equal(p.center.to_numpy()[indices],t.center)
        if label=='frank':
            for typ in ['Late','Early']:
                use=t.clean&t.distal&t.ac_class.eq(typ)
                groups['Frank'+typ]=indices[use]
                groups['Frank'+typ+'Both']=indices[use&t.dhs_class.eq('Both')]
        if label=='lineage':
            for typ in TEMPORAL:
                groups[typ]=indices[t.primary&t.ref_type.eq(typ)]
                groups[typ+'_separate']=indices[t.primary&t.ref_type.eq(typ)&t.separate_frank]
                groups[typ+'_disjoint']=indices[t.primary&t.ref_type.eq(typ)&t.no_frank_peak]
        if label=='atac':
            for typ in ['loss','gain','other']:
                groups[typ]=indices[t.selected&t.direction.eq(typ)]
    assert [len(groups[k]) for k in ['FrankEarly','FrankLate','loss','gain']]==[4986,5524,3782,8266]
    return groups

def run(tag):
    meta=read(DATA/f'{tag}_libraries.tsv')
    assert meta.public_name.is_unique
    sites=query()
    sets=indices(sites)
    ratios=CONTRASTS+[(a+b,c+b) for a,c in CONTRASTS if a in TEMPORAL for b in ['_separate','_disjoint']]
    rows=[]
    for s in meta.itertuples():
        f=DIR/(s.public_name+'.parquet')
        assert hash_file(f)==s.digest
        t=pd.read_parquet(f,use_threads=False)
        assert t[sites.columns].equals(sites)
        counts=t.drop(columns=sites.columns)
        summary={name:counts.iloc[idx].mean(axis=0) for name,idx in sets.items()}
        for num,den in ratios:
            u=summary[num]
            v=summary[den]
            for method in FILTERS:
                a=u[f'{method}_500']
                b=v[f'{method}_500']
                # Distances 501..2,000, pooled.
                c=u[f'{method}_2000']-a;d=v[f'{method}_2000']-b
                assert min(a,b,c,d)>0
                head=dict(sample=s.public_name,mark=tag,age=s.age,collection=s.collection_date,sex=s.sex,gt=s.gt,
                    numerator=num,denominator=den,n1=len(sets[num]),n0=len(sets[den]),method=method)
                for measure,value in [('core_ratio',np.log2(a/b)),('flank_ratio',np.log2(c/d)),
                                      ('enrichment',np.log2((a/b)/(c/d)))]:
                    rows.append(dict(**head,a=a,b=b,c=c,d=d,metric=measure,value=value))
    d=pd.DataFrame(rows)
    write(d,DATA/(tag+"_ratios.tsv.gz"))
    results=[]
    for (num,den,method,metric),g in d.groupby(['numerator','denominator','method','metric'],sort=False):
        for batch in ['unadjusted','collection','collection_sex']:
            group=None
            if batch=='collection':group=g.collection
            if batch=='collection_sex':group=g.collection+'_'+g.sex
            wt=g["gt"].eq("ctrl").to_numpy()
            assert wt.sum()==len(wt)//2
            summary=test(g.value,~wt,group)
            results.append(dict(numerator=num,denominator=den,n1=g.n1.iloc[0],n0=g.n0.iloc[0],
                    method=method,metric=metric,adjust=batch,**summary))
    out=pd.DataFrame(results)
    write(out,DATA/(tag+"_effects.tsv"))
    print(out.query("numerator in ['FrankLate','GC_mature_P14','GC_mature_P63','GC_mature_P4P7','GC_diff_P14'] and denominator in ['FrankEarly','GC_mature_P4P7','GC_diff_P4P7','GCP_postnatal','GC_mature_P14'] and metric=='core_ratio' and adjust=='collection'").pivot_table(index=['numerator','denominator'],columns='method',values='delta').round(4).to_string())
    print(out.query("numerator=='FrankLate' and denominator=='FrankEarly' and metric=='core_ratio' and adjust=='collection'")[['method','n1','n0','delta','se','lo','hi','p_perm']].round(4).to_string(index=False))

def interaction():
    early=read(DATA/'H3K27acEarly_effects.tsv')
    late=read(DATA/'H3K27acLate_effects.tsv')
    key=['numerator','denominator','n1','n0','method','metric','adjust']
    out=early[key].copy()
    assert out.equals(late[key])
    stats=pd.DataFrame([compare(dict(early=a,adult=b),'early','adult') for a,b in
                  zip(early.to_dict('records'),late.to_dict('records'),strict=True)])
    write(pd.concat([out,early.delta.rename("early"),late.delta.rename("adult"),stats],axis=1),DATA/'ac_interactions.tsv')

if __name__=="__main__":
    p=ArgumentParser()
    p.add_argument("--assay",choices=["H3K27acEarly","H3K27acLate","ATAC","interaction"],required=True)
    args=p.parse_args()
    if args.assay=="interaction":interaction()
    else:run(args.assay)
