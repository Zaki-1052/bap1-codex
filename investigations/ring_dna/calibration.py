# investigations/ring_dna/calibration.py
"""Can a model trained on the other chromosomes anticipate the RING1B-by-acetylation pattern?"""
from features import *
from scipy.stats import t as student

NAMES=['both_active','both_other','ub_active','ub_other','gap_gain','gap_below','extra','all_ring']


def contrast(z):
    assert (z[:,0]>0).all()
    a=z[:,1:]/z[:,[0]]
    total=z[:2].sum(0);ref=z[2:].sum(0)
    return np.vstack([a,a[0]-a[1],a[2]-a[3],a[0]-a[1]-a[2]+a[3],
                      total[1:]/total[0]-ref[1:]/ref[0]])


def calibration(frame,ctx):
    idx=['panel','stage','source','evaluate']
    out=[];support=[]
    for (panel,stage,source,fold),t in frame.groupby(idx):
        if source!='all':continue
        ps={'H2A':'ub','RING':'ring'}[panel]
        y=ctx[ctx.panel==ps].set_index('row')
        verify=y.loc[t.row]
        assert np.array_equal(verify.center,t.center) and np.array_equal(verify.chrom,t.chrom)
        np.testing.assert_allclose(t.total+t.predicted_T,verify[f'core_adult_total_B{fold}_d'],atol=2e-6)
        # Group annotation is used only after prediction. Neither label was used in training.
        q=t.assign(eligible=verify.ub_direction.eq('gain').values&verify.ring_direction.isin(['gain','other']).values,
                   ac=verify.ctrl_ac.values,rg=verify.ring_direction.eq('gain').values,
                   observed=(t.total+t.predicted_T)).query('eligible').copy()
        q['code']=(2*(~q.rg).astype(int)+(~q.ac).astype(int))
        z=np.zeros((19,4,6))
        j=pd.Categorical(q.chrom,categories=AUTO).codes
        vals=q[['observed','predicted_T','total','mc','hmc']].to_numpy()
        np.add.at(z,(j,q.code.to_numpy()),np.column_stack([np.ones(len(q)),vals]))
        a=contrast(z.sum(0))
        np.testing.assert_allclose(a[:,0],a[:,1]+a[:,2],atol=1e-6)
        for n,k in enumerate(AUTO):
            joined=contrast(z.sum(0)-z[n])
            for i,label in enumerate(NAMES):
                support.append(dict(panel=panel,stage=stage,evaluate=fold,item=label,chrom=k,
                                    observed=joined[i,0],expected=joined[i,1],residual=joined[i,2]))
        for i,label in enumerate(NAMES):
            out.append(dict(panel=panel,stage=stage,evaluate=fold,item=label,observed=a[i,0],expected=a[i,1],
                        residual=a[i,2],residual_m=a[i,3],residual_h=a[i,4],**{f'n{k+1}':int(n) for k,n in enumerate(z[:,:,0].sum(0))}))
    rows=pd.DataFrame(out)
    aux=pd.DataFrame(support)
    keys=['panel','stage','item']
    out=[]
    for labels,z in rows.groupby(keys):
        assert len(z)==2
        w=aux.merge(z[keys].iloc[:1],how='inner')
        row=dict(zip(keys,labels))
        for field in ['n1','n2','n3','n4']:
            assert z[field].nunique()==1
            row[field]=z.iloc[0][field]
        for field in ['observed','expected','residual']:
            val=z[field].mean()
            v=w.groupby('chrom')[field].mean().loc[AUTO].values
            h=student.ppf(.975,18)*np.sqrt(18/19*((v-v.mean())**2).sum())
            row.update({field:val,field+'_lo':val-h,field+'_hi':val+h})
        out.append(row)
    return rows,pd.DataFrame(out)


if __name__=='__main__':
    frame=pd.read_parquet(KEEP/'tree_residual.parquet',use_threads=False)
    x=properties()
    raw,m=calibration(frame,x)
    write(raw,TAB/'calibration_splits.tsv',float_format='%.9g')
    write(m,TAB/'calibration.tsv',float_format='%.10g')
    print(m.query("item in ['extra','gap_gain','all_ring']").round(2).to_string(index=False))
