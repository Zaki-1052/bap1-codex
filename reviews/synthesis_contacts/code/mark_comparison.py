# reviews/synthesis_contacts/code/mark_comparison.py
"""Compare two histone signals at bins independently ranked by the other age's H3K27me3."""
from pathlib import Path
import h5py
import numpy as np
import pandas as pd
from scipy.stats import t
from anchors import OUT,R,W,AUTO,hash_file


def memberships(d,ref):
    x=d[ref+'_me3_percent']
    hi=x<=.5
    lo=(x>2.5)&(x<=12)
    assert hi.sum()==430 and lo.sum()==8179
    assert np.array_equal(hi,d['hub' if ref=='adult' else 'early_hub'])
    return hi,lo


def contrast(q,measurement):
    a=q[measurement].to_numpy()
    g=q.condition.eq('mut').astype(float)
    X=np.column_stack([np.ones(len(q)),g,pd.get_dummies(q.batch,drop_first=True).astype(float)])
    assert np.linalg.matrix_rank(X)==X.shape[1] and np.isfinite(a).all()
    df=len(q)-X.shape[1]
    assert df>0
    b=np.linalg.lstsq(X,a,rcond=None)[0]
    s2=np.sum((a-X@b)**2)/df
    se=np.sqrt(s2*np.linalg.inv(X.T@X)[1,1])
    eq=q.groupby(['batch','condition'])[measurement].mean().unstack()
    v=eq['mut']-eq['ctrl']
    np.testing.assert_allclose(b[1],a[g==1].mean()-a[g==0].mean(),atol=1.e-8)
    return dict(n_ctrl=(g==0).sum(),n_mut=(g==1).sum(),ctrl=a[g==0].mean(),mut=a[g==1].mean(),
                delta=b[1],lo=b[1]-t.ppf(.975,df)*se,hi=b[1]+t.ppf(.975,df)*se,
                by_date_mean=v.mean(),n_dates=len(v),by_date_min=v.min(),by_date_max=v.max())


def signals(d):
    meta=pd.read_table(R/'results/core/individual_tracks.tsv')
    slots=meta.query('mark in ["me3","ub"] and stage in ["P12","adult"] and role=="primary"')
    assert len(slots)==36
    cdates=pd.read_table(R/'investigations/ub_composition/results/p99_other_marks.tsv').set_index('track')
    rows=[]; source=[]
    for row in slots.itertuples():
        path=W/'retained/signal'/(row.track+'.h5')
        if row.stage=='adult':
            rec=cdates.loc[Path(row.path).name]
            assert row.condition==rec.genotype
            date=rec.date
        else:
            date=row.batch
        vals=np.zeros(len(d))
        with h5py.File(path,'r') as f:
            assert f.attrs['sha256']==row.sha256
            for c in AUTO:
                g=d[(d.chrom==c)&d.valid]
                pos=(g.start.to_numpy()//50)[:,None]+np.arange(500)[None,:]
                vals[g.index]=f[c][:][pos].mean(axis=1,dtype='float64')
        source.append(dict(track=row.track,path=path,sha256=hash_file(path),assay_sha256=row.sha256))
        for ref in ['adult','P12']:
            if row.mark=='me3' and row.stage==ref: continue
            top,other=memberships(d,ref)
            for name,k in [('complete',d.valid),('no_Hox',d.valid&~d.hox)]:
                a=vals[top&k].mean()
                b=vals[other&k].mean()
                assert a>0 and b>0
                rows.append(dict(stage=row.stage,reference=ref,assay=row.mark,track=row.track,condition=row.condition,
                                 batch=date,mask=name,n_top=int((top&k).sum()),n_other=int((other&k).sum()),
                                 top=a,other=b,value=np.log2(a/b)))
    pd.DataFrame(source).to_csv(OUT/'checks/mark_sources.tsv',sep='\t',index=False)
    return pd.DataFrame(rows)


def pc1(d):
    rows=[]
    for age in ['P13','adult']:
        f=pd.read_table(R/f'results/core/{age}_pc1.tsv.gz')
        samples=[f'{gt}_M{i}' for gt in ['ctrl','mut'] for i in [1,2,3]]
        f=f.set_index(['chrom','start'])[samples].reindex(pd.MultiIndex.from_frame(d[['chrom','start']])).reset_index()
        finite=f[samples].notna().all(axis=1)
        for ref in ['adult','P12']:
            hi,lo=memberships(d,ref)
            for name,m in [('complete',d.valid),('no_Hox',d.valid&~d.hox)]:
                k=m&finite
                for col in samples:
                    a=f.loc[k&hi,col].mean()
                    b=f.loc[k&lo,col].mean()
                    rows.append(dict(stage=age,reference=ref,assay='pc1',track=age+'_'+col,condition=col.split('_')[0],
                                     batch='one',mask=name,n_top=int((k&hi).sum()),n_other=int((k&lo).sum()),top=a,
                                     other=b,value=a-b))
    return pd.DataFrame(rows)


def main(d):
    q=pd.concat([signals(d),pc1(d)],ignore_index=True)
    q.to_csv(OUT/'results/marks_by_library.tsv',sep='\t',index=False)
    rows=[]
    for (assay,stage,reference,mask),g in q.groupby(['assay','stage','reference','mask']):
        for measurement in (['value','top','other'] if assay=='pc1' else ['value']):
            rows.append(dict(assay=assay,stage=stage,reference=reference,mask=mask,quantity=measurement,
                          n_top=g.n_top.iloc[0],n_other=g.n_other.iloc[0],**contrast(g,measurement)))
    t=pd.DataFrame(rows)
    t.to_csv(OUT/'results/marks.tsv',sep='\t',index=False)
    print(t.round(4).to_string(index=False))
    print('Overlap of 430 reference groups',int((d.hub&d.early_hub).sum()))
    print('H3K27me3 high overlap with ac high',int((d.hub&d.ac_top).sum()))
    print('PC1 quantity = top minus other (or named element), histone quantity = log2(top/other) within library')


if __name__=='__main__':
    main(pd.read_table(OUT/'data/grid.tsv.gz'))
