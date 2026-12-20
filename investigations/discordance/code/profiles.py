# investigations/discordance/code/profiles.py
"""Aggregate mark profiles to check signal localization on the selected regions."""
from describe import *
from itertools import product

def assay_meta():
    meta=read(TAB/'marks.tsv').set_index('name')
    qc=read(TAB/'marks_qc.tsv').set_index('name')
    assert meta.index.equals(qc.index)
    meta['lib']=qc.readable
    meta['arm']=meta.stage+'_'+meta.mark
    return meta

def selection_weights(r,ok,s,which,spec):
    y=s[ok.loc[s.ref,which].to_numpy()&s[spec].isin(ACTIONS[:4])].copy()
    # A different selection can be made on each rotation. Only one evaluation per rotation.
    y['weight']=1/(36*y.groupby(['split',spec]).ref.transform('size'))
    w=y.groupby([spec,'ref']).weight.sum().unstack(fill_value=0).T
    np.testing.assert_allclose(w.sum(),1.)
    return w

def get_marks(zone):
    return pd.read_parquet(TAB/f'chromatin_{zone}.parquet').set_index('row')

def pool_mark_summary(mat,w,meta):
    # Return genotype mean of per-date log ratios between aggregate signals.
    # Relative to library coverage or on the original track scale. Group contrasts cancel it.
    rows=[]
    for assay,m in meta[meta.main].groupby('arm'):
        z=mat.loc[w.index,m.index].to_numpy(dtype=float)
        if m.kind.iloc[0]=='count':z*=1e6/m.lib.to_numpy()
        a=pd.DataFrame(z.T@w.to_numpy(),index=m.index,columns=w.columns)
        assert a.to_numpy().min()>0
        u=a.join(m[['gt','collection']]).groupby(['collection','gt']).mean()
        for b,v in u.groupby(level=0):
            x=v.loc[(b,'ctrl')]
            y=v.loc[(b,'mut')]
            for group in a:
                rows.append((assay,b,group,x[group],y[group],np.log2(y[group]/x[group])))
    return pd.DataFrame(rows,columns=['assay','collection','group','ctrl','mut','effect'])

def full():
    r,ok,s,w=load()
    m=assay_meta()
    splits=read(TAB/'splits.tsv').set_index('split')
    arms={}
    for which in ['main','distal','one_peak','promoter','multi','full']:
        for spec in ['group','rank']:
            arms[which,spec]=selection_weights(r,ok,s,which,spec)
    for mask in ['windows','profiles']:
        for name,a in w.groupby('comparison'):
            sel=a.loc[ok.loc[a.row,mask].to_numpy()].copy()
            sel['w']=sel.weight/sel.groupby(['assignment','group']).weight.transform('sum')/8
            ww=sel.groupby(['group','row']).w.sum().unstack(fill_value=0).T
            np.testing.assert_allclose(ww.sum(),1.)
            arms[mask,name]=ww
    output=[]
    held=[]
    for z in ALL:
        mat=get_marks(z)
        for (which,spec),ww in arms.items():
            if (which=='full' and z!='full') or (which not in ['profiles','multi'] and z not in MAIN):continue
            output.append(pool_mark_summary(mat,ww,m).assign(zone=z,mask=which,spec=spec))
        if z not in MAIN:continue
        for mark in ['ub','ac']:
            v=m.query("stage=='adult' and mark==@mark")
            zz=mat.loc[:,v.index]/v.lib*1e6
            effects={}
            for d,sub in v.groupby('collection'):
                means=[zz[sub.index[sub['gt'].eq(gt)]].mean(axis=1) for gt in ['ctrl','mut']]
                effects[d]=np.column_stack(means)
            for i,g in s.groupby('split'):
                hh=[v for k,v in effects.items() if k not in splits.loc[i,mark+'_sel'].split('|')]
                for spec in ['group','rank']:
                    for which in ['main','distal']:
                        q=g[ok.loc[g.ref,which].to_numpy()&g[spec].isin(ACTIONS[:4])]
                        for group,h in q.groupby(spec):
                            mu=np.stack([v[h.ref].mean(axis=0) for v in hh])
                            assert mu.min()>0
                            held.append((i,spec,which,z,group,mark,np.log2(mu[:,1]/mu[:,0]).mean()))
    o=pd.concat(output)
    write(o,TAB/'aggregate_marks.tsv.gz')
    summary=o.groupby(['mask','spec','group','zone','assay']).effect.mean().unstack()
    print(summary.loc[('distal','group')].round(3).to_string())
    print(summary.loc['windows'].round(3).to_string())
    h=pd.DataFrame(held,columns=['split','spec','mask','zone','group','assay','effect'])
    write(h,TAB/'held_profiles.tsv.gz')
    print(h.loc[(h['mask']=='distal')&(h.spec=='group')].groupby(['group','zone','assay']).effect.mean().unstack().round(3))

if __name__=='__main__':full()
