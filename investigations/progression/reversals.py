# investigations/progression/reversals.py
"""Which *same intervals* show one direction at P12 and the other in adults?"""
from data import *
from scipy.stats import spearmanr
from scipy.stats import t as student
from scipy.stats import false_discovery_control

LEGACY=HERE.parent/'spatial/legacy'
KEY=COLUMNS+['name']
ORDER=['P12_mc','P12_hmc','adult_mc','adult_hmc']
STATES=['M-H+','M+H-','M-H-','M+H+','zero']


def merge():
    dfs=[]
    for age in AGE:
        q=read(LEGACY/f'{age}_genes.tsv.gz')
        names=['mc_delta','hmc_delta','mc_q','hmc_q','num_contexts','mean_coverage']
        v=q[KEY+names+['analysis']].copy()
        v=v.rename(columns={k:age+'_'+k for k in names})
        dfs.append(v)
    t=dfs[0].merge(dfs[1],on=KEY+['analysis'],how='outer',indicator=True,validate='one_to_one')
    print('shared availability',t._merge.value_counts())
    shared=t[t._merge.eq('both')].drop(columns='_merge').copy()
    a=read(TAB/'genes_mc.tsv.gz')
    b=read(TAB/'genes_hmc.tsv.gz')
    assert a[[*COLUMNS,'id']].equals(b[[*COLUMNS,'id']])
    coords=read(OUT/'genes.tsv.gz')
    ids=coords.set_index('gene_id').loc[a.id]
    assert np.array_equal(ids[COLUMNS].to_numpy(),a[COLUMNS].to_numpy())
    # Vendor annotation end is one below the end of the matching GTF record.
    # Use this only for identity matching. Each analysis retains its own windows.
    paired=a[['id',*COLUMNS,'ncg']].assign(name=ids.name.to_numpy(),end=a.end-1,
             P12_mc_common=a.y,P12_hmc_common=b.y,adult_mc_common=a.a,adult_hmc_common=b.a)
    v=shared.merge(paired,on=KEY,how='left',validate='one_to_one')
    print('fixed grid match',v.id.notna().sum())
    for f in ORDER:
        i=v[f+'_common'].notna()
        print(f,int(i.sum()),spearmanr(v.loc[i,f+'_delta'],v.loc[i,f+'_common']).statistic)
    assert v.id.notna().sum()>16000
    return v


def state(m,h,threshold=0):
    q=np.select([(m< -threshold)&(h>threshold),(m>threshold)&(h< -threshold),
               (m< -threshold)&(h< -threshold),(m>threshold)&(h>threshold)],STATES[:4],default='zero')
    return q


def frequencies(v):
    rows=[]
    a=v.copy()
    for age in AGE:a[age+'_both']=a[age+'_mc_q'].lt(.05)&a[age+'_hmc_q'].lt(.05)
    for cohort,mask in [('vendor',np.ones(len(a),bool)),('clean',a.analysis),('matched',a.id.notna()&a.analysis)]:
        b=a.loc[mask].copy()
        for scheme in ['vendor','common']:
            if cohort!='matched' and scheme=='common':continue
            y=np.stack([b[f+'_delta'].to_numpy()*100 if scheme=='vendor' else b[f+'_common'].to_numpy() for f in ORDER])
            assert np.isfinite(y).all()
            for threshold in [0,.5,1.,2.]:
                early=state(y[0],y[1],threshold)
                late=state(y[2],y[3],threshold)
                for selection,idx in [('all',np.ones(len(b),bool)),('P12_both',b.P12_both),
                   ('adult_both',b.adult_both),('both_ages',b.adult_both&b.P12_both),
                   ('P12_only',b.P12_both&~b.adult_both),('adult_only',~b.P12_both&b.adult_both)]:
                    d=pd.crosstab(early[idx],late[idx]).reindex(index=STATES,columns=STATES,fill_value=0)
                    assert d.values.sum()==int(idx.sum())
                    for i,j in product(STATES,repeat=2):
                        rows.append(dict(cohort=cohort,measurement=scheme,threshold=threshold,selection=selection,
                                    early=i,adult=j,n=d.loc[i,j],early_total=d.loc[i].sum(),adult_total=d[j].sum(),
                                    population=int(idx.sum())))
    tab=pd.DataFrame(rows)
    write(tab,TAB/'cross_age_directions.tsv.gz')
    primary=tab.query("threshold==0 and measurement=='vendor' and cohort=='vendor'")
    print(primary.query("early=='M-H+' and adult=='M+H-'").to_string(index=False))
    for k in ['all','both_ages']:
        print(k,primary.query('selection==@k').pivot(index='early',columns='adult',values='n').to_string(),flush=True)
    write(a,TAB/'release_comparison.tsv.gz',float_format='%.9g')


def estimates():
    t,m=inputs('genes')
    use=dict(populations('genes',t))['genes']
    g=t.loc[use].reset_index(drop=True)
    m=m[use]
    z=g[['id','name',*COLUMNS,'ncg']].copy()
    for k,e in enumerate(AGE):
        md=META.loc[META.stage.eq(e)]
        cov=[np.ones(8),md.condition.eq('mutant').to_numpy(),md.sex.eq('male').to_numpy()]
        if e=='adult':cov.append(md.batch.eq(2).to_numpy())
        X=np.column_stack(cov)
        design=np.linalg.solve(X.T@X,X.T)
        df=len(X)-X.shape[1]
        for j,label in enumerate(['mc','hmc']):
            y=m[:,8*k:8*(k+1),j].T
            fit=design@y
            stderr=np.sqrt(np.sum((y-X@fit)**2,axis=0)/df*np.sum(design[1]**2))
            np.testing.assert_allclose(fit[1],y[4:].mean(axis=0)-y[:4].mean(axis=0),atol=1.e-8)
            z[e+'_'+label]=fit[1]
            z[e+'_'+label+'_se']=stderr
            z[e+'_'+label+'_df']=df
    return z


def conjunction():
    z=estimates()
    # Descriptive simultaneous evidence: intersection-union test. A small
    # maximum one-sided p requires *each* of the four inequalities to hold.
    q=z[ORDER].to_numpy(float)
    s=z[[f+'_se' for f in ORDER]].to_numpy(float)
    df=z[[f+'_df' for f in ORDER]].to_numpy(float)
    rows=[]
    assert np.isfinite(s).all() and np.all(s>=0) and np.all(np.abs(q[s==0])<1.e-10)
    print('zero residual error with zero effect', (s==0).sum(axis=0))
    z['any_zero_error']=np.any(s==0,axis=1)
    for threshold in [0.,.5,1.,2.]:
        for label,sign in [('switch',[-1,1,1,-1]),('reverse',[1,-1,-1,1]),
                           ('stable_A',[1,-1,1,-1]),('stable_B',[-1,1,-1,1])]:
            aligned=q*np.array(sign)[None,:]
            min_direction=aligned.min(axis=1)
            # Zero-count, zero-variance rows cannot support any stipulated direction.
            # Keep them in the multiple testing family with p=1 for that contrast.
            tstat=np.divide(aligned-threshold,s,where=s>0,out=np.full_like(s,-np.inf))
            p=student.sf(tstat,df).max(axis=1)
            qq=false_discovery_control(p,method='bh')
            name=label+'_'+str(threshold)
            z[name+'_p']=p
            z[name+'_q']=qq
            rows.append(dict(threshold=threshold,model='stage_t',event=label,n=len(z),
                   point=(min_direction>threshold).sum(),p10=(p<.1).sum(),p05=(p<.05).sum(),BH05=(qq<.05).sum(),
                   smallest=p.min(),minimum_q=qq.min()))
    write(z,TAB/'gene_conjunctions.tsv.gz',float_format='%.8g')
    tab=pd.DataFrame(rows)
    print(tab.to_string(index=False))
    write(tab,TAB/'gene_conjunction_counts.tsv')

if __name__=='__main__':
    x=merge()
    frequencies(x)
    conjunction()
