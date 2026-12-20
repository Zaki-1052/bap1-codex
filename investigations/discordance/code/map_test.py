# investigations/discordance/code/map_test.py
"""An exact-coordinate overlay between the two earlier investigations."""
from regional_data import *
from scipy.stats import spearmanr
from itertools import product

COLUMNS=['adult_T','adult_share','adult_M','adult_H','P12_T','P12_share',
         'all_CAC_diff','all_CAC_base','all_CC_diff','all_other_CA_diff',
         'emseq_CAC','wgbs_CAC','adult_gst_response','adult_k36me2_baseline',
         'adult_k36me2_meanrank','adult_ub_response','adult_ub_raw','P12_ub_raw',
         'adult_ac_raw','P12_ac_raw','adult_atac_raw','adult_k27_raw',
         'adult_k36me2_response','cov_change','adult_change','P13_change','adult_ctrl',
         'gc_frac','genes_bp','ntss','adult_T_1','adult_T_2','full_total','far_CAC_diff',
         'adult_T_ctrl','adult_share_ctrl']
MB=['chrom','mb']
MEAS=['ub_map','ub_inter','ub_genic','me1_map']
CHEM=['adult_T','adult_share','adult_M','adult_H','P12_T','P12_share',
      'all_CAC_diff','all_CC_diff','adult_gst_response']

def sources():
    t=pd.read_parquet(TAB/'regional.parquet')
    t=t.loc[t.valid].copy()
    comp=read(R/'reviews/synthesis_contacts/data/grid.tsv.gz')
    comp=comp.loc[comp.valid,KEY+['hub','ordinary','early_hub','hub_ring','ac_top']]
    x=t.merge(comp,how='left',on=KEY,validate='one_to_one')
    mp=t.loc[t.map_ok].groupby(MB)
    a=mp[COLUMNS].mean().join(mp[MEAS].first()).join(mp.size().rename('bins')).reset_index()
    assert (mp.ub_map.nunique()==1).all()
    a=a[a.bins>=20].reset_index(drop=True)
    print('1 Mb',len(a),'bins used',a.bins.sum())
    return t,a,x

def corr(d,xx,yy,label):
    # Pairwise ranked complete-case estimates. Summarize both ordinary
    # and within-unit correlations, never fill missing map values with zero.
    v=sorted(set(xx+yy))
    mat=d[v].corr(method='spearman')
    present=d[v].notna().to_numpy(dtype='i8')
    n=pd.DataFrame(present.T@present,index=v,columns=v)
    vals=[]
    for k in xx:
        for l in yy:
            if k==l:continue
            vals.append(dict(unit=label,predictor=k,outcome=l,n=n.loc[k,l],rho=mat.loc[k,l]))
    return pd.DataFrame(vals)

def grouped(a,measure,n=5):
    use=a[measure].notna()
    v=a.loc[use].copy()
    v['fifth']=pd.qcut(v[measure],n,labels=False)+1
    tab=[]
    for h,q in v.groupby('fifth'):
        for k in COLUMNS:
            obs=q[k].dropna()
            tab.append(dict(predictor=measure,fifth=h,field=k,n_units=len(obs),avg=obs.mean(),median=obs.median(),
                            low1=(obs< -1).sum(),high1=(obs>1).sum(),negative=(obs<0).sum(),positive=(obs>0).sum()))
    return pd.DataFrame(tab)

def timing(x):
    q=x[x.hub.notna()].copy()
    rec=[]
    for k in ['hub','ordinary','early_hub','hub_ring','ac_top']:
        z=q.loc[q[k].eq(True)]
        for f in COLUMNS:
            y=z.dropna(subset=[f])
            b=np.array([y.loc[y.chrom.ne(c),f].mean() for c in AUTO])
            u=y[f].mean()
            ci=np.std(b)*np.sqrt(18)*2.100922
            rec.append([k,len(y),f,u,u-ci,u+ci,y[f].median(),(y[f]>0).sum()])
    return pd.DataFrame(rec,columns=['panel','n','field','mean','genome_lo','genome_hi','median','positive'])

def main():
    t,a,x=sources()
    # Original output for comparison, signed orientation explicitly tested.
    assert len(t)==86553 and t.chrom.nunique()==19
    assert np.all(t.groupby(MB).size()<=40)
    q=t[t.map_ok].merge(a[MB],on=MB,validate='many_to_one')
    within=q[COLUMNS]-q.groupby(MB)[COLUMNS].transform('mean')
    predictors=['adult_T','adult_share','all_CAC_diff','adult_ub_raw','P12_ub_raw','adult_ac_raw',
                'P12_ac_raw','adult_atac_raw','adult_ub_response','adult_k36me2_response',
                'adult_k27_raw','cov_change','adult_change','P13_change']
    r=[corr(t,predictors,CHEM,'25kb'),corr(a,MEAS+predictors,COLUMNS,'1Mb'),corr(within,predictors,CHEM,'within_1Mb')]
    bt=pd.concat(r,ignore_index=True)
    w=pd.concat([grouped(a,k) for k in MEAS],ignore_index=True)
    time=timing(x)
    write(time,TAB/'contact_dna.tsv')
    write(a,TAB/'maps.tsv.gz')
    write(bt,TAB/'map_rho.tsv')
    write(w,TAB/'map_fifths.tsv')
    sel=['adult_T','adult_share','all_CAC_diff','adult_gst_response']
    print(bt[bt.outcome.isin(sel)].pivot(index=['unit','predictor'],columns='outcome',values='rho').round(3).to_string())
    print(w[w.predictor=='ub_map'].pivot(index='field',columns='fifth',values='avg').round(3).to_string())
    print(time.pivot(index='field',columns='panel',values='mean').round(3).to_string())
    print(time.groupby('panel').n.max())

if __name__=='__main__':main()
