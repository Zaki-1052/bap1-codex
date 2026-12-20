# investigations/discordance/code/check_pilots.py
"""Compare deep group tracks with pilot values at identical cytosines in each pilot pairing."""
from estimate import *
from pilot_ch import DEST, SID, AUTO, PAIRS

def averaged(r,d,w):
    p=[]
    for fold,y in [(False,d),(True,w)]:
        a=y[y['mask'].isin(['main','distal','windows'])].copy()
        g=a.groupby(SUB+['group','row']).w.sum().reset_index()
        g['w']/=(8 if fold else 48)
        np.testing.assert_allclose(g.groupby(SUB+['group']).w.sum(),1)
        p.append(g)
    t=pd.concat(p,ignore_index=True)
    keys=SUB+['group']
    labels=t[keys].drop_duplicates().reset_index(drop=True)
    i=pd.MultiIndex.from_frame(labels).get_indexer(pd.MultiIndex.from_frame(t[keys]))
    j=r.index.get_indexer(t.row)
    assert min(i.min(),j.min())>=0
    weights=sparse.csr_matrix((t.w,(i,j)),shape=(len(labels),len(r)))
    return labels,weights

def compare():
    r,d,w=read_designs()
    labels,weights=averaged(r,d,w)
    dat=pd.concat([pd.read_parquet(DEST/f'{c}.parquet',use_threads=False) for c in AUTO],ignore_index=True)
    rows=[]
    for (context,pair,method,zone),g in dat.groupby(['context','pair','method','zone']):
        pos=[int(z) for z in list(pair)]
        assert len(pos) in [2,4]
        y=g.set_index('row').loc[r.index]
        assert len(y)==len(r)
        n=y.n.to_numpy(float)
        matched=n>0
        inv=np.divide(100.,n,out=np.zeros_like(n),where=matched)
        base=y[[SID[p] for p in pos if p<2]].mean(axis=1).to_numpy(float)
        mut=y[[SID[p] for p in pos if p>=2]].mean(axis=1).to_numpy(float)
        raw=np.column_stack([base,mut,y.deep_ctrl,y.deep_mut])
        assert np.all(np.isfinite(raw))
        assert np.all((raw>=0)&(raw<=n[:,None]))
        for estimator in ['equal','sites']:
            mass=weights@matched
            if estimator=='equal':
                ans=weights@(raw*inv[:,None])/mass[:,None]
            else:
                ans=100*(weights@raw)/(weights@n[:,None])
            a,b,c,e=ans.T
            rows.append(labels.assign(context=context,pair=pair,method=method,zone=zone,estimator=estimator,
                                      weight_retained=mass,points=weights@n,control=a,mutant=b,diff=b-a,
                                      deep_control=c,deep_mutant=e,deep_diff=e-c))
    x=pd.concat(rows,ignore_index=True)
    write(x,TAB/'pilot.tsv.gz')
    # Display the two male comparisons that map to the same adult pool stratum.
    keep=(x['mask'].eq('main')&x.spec.eq('group')&x.model.eq('control'))|(x['mask'].eq('windows')&x.spec.isin(['raw_U','ring']))
    q=x.loc[keep&x.zone.isin(['core','mid','outer'])&x.context.eq('CAC')&x.pair.isin(['02','13'])&x.estimator.eq('equal')]
    print(q.pivot(index=['spec','group','zone'],columns=['method','pair'],values=['diff','deep_diff','weight_retained']).round(3).to_string())
    # Positive excess at the shoulders compared with both axes individually.
    f=x.loc[(x['mask']=='main')&(x.spec=='group')&(x.model=='control')].copy()
    f['sign']=np.where(f.group.isin(['U','A']),-1,1)
    f['interaction']=f.sign*f['diff']
    f['deep_interaction']=f.sign*f.deep_diff
    q=f.groupby(['context','pair','method','zone','estimator'])[['interaction','deep_interaction']].sum().reset_index()
    write(q,TAB/'pilot_interactions.tsv')
    print(q[(q.context=='CAC')&(q.zone=='mid')].round(3).to_string(index=False))

if __name__=='__main__':compare()
