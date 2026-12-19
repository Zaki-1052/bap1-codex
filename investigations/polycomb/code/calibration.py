# investigations/polycomb/code/calibration.py
"""Check influence of library omissions and alternative genotype assignments on the joint pattern.
No P-value is attributed to the exploratory selection process.
"""
from joint import *
from itertools import combinations,product
from scipy.stats import rankdata

def labels(n,blocks):
    # Per block the same number of control and mutant libraries is retained.
    choices=[list(combinations(list(i)+[j+n for j in i],len(i))) for i in blocks]
    arrays=[]
    for a in product(*choices):
        idx=[i for z in a for i in z]
        assert len(idx)==n
        y=np.ones(2*n)
        y[idx]=-1
        arrays.append(y/n)
    return np.stack(arrays)

def leaveout(n):
    v=np.r_[-np.ones(n),np.ones(n)]
    out=[v/n]
    for i in range(n*2):
        w=v.copy()
        w[i]=0
        w[:n]/=abs(w[:n].sum());w[n:]/=w[n:].sum()
        out.append(w)
    return np.stack(out)

def classify_joint(x,d,low):
    cut=np.quantile(x[~d.held],1/3 if low else 2/3,axis=0)
    return (x<=cut if low else x>cut).astype(float)

def combine(d,p,k,observed,phase):
    rows=[]
    for dataset,v in [('all',np.ones(len(d),bool)),('holdout',d.held.to_numpy())]:
        z=d[v]
        a,b=p[v],k[v]
        total=a.T@b
        na,nk=total.shape
        x,y=np.meshgrid(np.arange(na),np.arange(nk),indexing='ij')
        data=dict(set=dataset,early=x.ravel(),k36=y.ravel(),n=total.ravel())
        for name in ['relative_new','cross','GT1','me3_d','adjusted']:
            m=z[name].to_numpy(float)
            plate=a.T@(b*m[:,None])
            data[name]=plate.ravel()
            data[name+'_contrast']=(plate/total-(m.sum()-plate)/(len(z)-total)).ravel()
        frame=pd.DataFrame(data)
        effect=frame.iloc[0]
        assert (effect['n'],effect['relative_new'])==observed[dataset],(effect.iloc[:6],observed[dataset])
        rows.append(frame)
    return pd.concat(rows,ignore_index=True).assign(mode=phase)

def main():
    d=classify(calibrated(test_frame('all'),'all')[0],'holdout')
    u=fetch('ub','local').set_index('row').loc[d.row]
    y=d.me3_d.to_numpy()
    # Avoid using the actual early or K36 labels for baseline residualization.
    cols=U+AC+['lntss','lnref','gc','atac_c','protein_body','cgi']
    z=sm.add_constant(d[cols].to_numpy(float))
    f=sm.OLS(y,z).fit()
    d['adjusted']=f.resid
    ec=tracknames('me3','ctrl','P12')+tracknames('me3','mut','P12')
    kc=tracknames('k36me2','ctrl')+tracknames('k36me2','mut')
    early=np.log2(1+u[ec].to_numpy(float));k36=np.log2(1+u[kc].to_numpy(float))
    assert [[v.split('_')[-2] for v in ec[i:i+2]] for i in (0,2,4,6)]==[['230815']*2,['241206']*2]*2
    assert all(v.endswith(('_1','_2','_3','_5','_6')) for v in kc)
    ew=labels(4,[[0,1],[2,3]]);kw=labels(5,[range(5)])
    np.testing.assert_allclose(early@ew[0],d.e_me3_d,atol=1e-6)
    np.testing.assert_allclose(k36@kw[0],d.k36me2_d,atol=1e-6)
    observed={tag:(int(((g.early==3)&(g.k36==1)).sum()),int(((g.early==3)&(g.k36==1)&g.relative_new).sum()))
              for tag,g in [('all',d),('holdout',d[d.held])]}
    perm=combine(d,classify_joint(early@ew.T,d,False),classify_joint(k36@kw.T,d,True),observed,'permute')
    loo=combine(d,classify_joint(early@leaveout(4).T,d,False),classify_joint(k36@leaveout(5).T,d,True),observed,'omit')
    write(pd.concat([perm,loo]),TAB/'assignment_checks.tsv.gz')
    write(pd.DataFrame(ew,columns=ec).rename_axis('id').reset_index(),TAB/'P12_assignments.tsv')
    write(pd.DataFrame(kw,columns=kc).rename_axis('id').reset_index(),TAB/'K36_assignments.tsv')
    rows=[]
    for stage,dat in [('permute',perm),('omit',loo)]:
        for section,g in dat.groupby('set'):
            for which,mask in [('both',g['n']>0),('early',g.k36==0),('K36',g.early==0)]:
                for marker in ['relative_new','relative_new_contrast','cross','GT1','me3_d_contrast','adjusted_contrast']:
                    scores=g.loc[mask,marker].to_numpy()
                    rows.append(dict(mode=stage,set=section,vary=which,metric=marker,n=len(scores),observed=scores[0],
                               min_alt=scores[1:].min(),max_alt=scores[1:].max(),p50_alt=np.median(scores[1:]),
                               as_extreme=int((scores>=scores[0]-1e-12).sum())))
    summary=pd.DataFrame(rows)
    write(summary,TAB/'assignment_summary.tsv')
    print(summary[(summary.set=='all')&summary.metric.isin(['relative_new','cross','adjusted_contrast'])].round(3).to_string(index=False))
    # Independently exchange adult H3K27me3 assignments for each measured library contrast.
    weights=read(TAB/'joint_weights_all.tsv.gz')
    mc=tracknames('me3','ctrl')+tracknames('me3','mut')
    response=labels(4,[[0],[1],[2,3]])
    rec=[]
    for mode in ['raw','basic','loc','history']:
        sel=weights[weights.test.eq('combined')&weights['mode'].eq(mode)].set_index('landmark')
        idx=d.set_index('landmark').loc[sel.index].row
        raw=u.loc[idx,mc].to_numpy()
        high=sel.w_high.to_numpy()@raw;low=sel.w_low.to_numpy()@raw
        contrasts=np.log2(high/low)
        entry=read(TAB/'joint_ratio_all.tsv.gz')
        expected=entry[entry.test.eq('combined')&entry['mode'].eq(mode)&entry.window.eq('local')].ratioD.item()
        np.testing.assert_allclose(contrasts@response[0],expected,atol=1e-8)
        z=pd.DataFrame(response,columns=mc)
        z['mode']=mode;z['estimate']=response@contrasts
        rec.append(z)
    write(pd.concat(rec),TAB/'adult_label_checks.tsv')
if __name__=='__main__':main()
