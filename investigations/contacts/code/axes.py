# investigations/contacts/code/axes.py
"""Compare chromatin correlates of the amount and composition of modified CpGs."""
from common import *
from axis_table import MARKS_TEST,PANEL
from sklearn.linear_model import Ridge
from sklearn.metrics import r2_score
from sklearn.preprocessing import StandardScaler
from scipy.stats import spearmanr
from prediction import compare

UK='adult_ub_response'
PC='adult_change'
K3='adult_k36me2_response'
NONCG=['ac','atac','me3','ring','k36me3']
SEQ=['log_nref','fraction_covered','log_genes_bp','log_islands_bp','log_ntss','log_atac_bp','log_ac_bp','log_ub_bp']
BASE=SEQ+['P13_meanpc','adult_meanpc']+[f'{age}_{mark}_meanrank' for age,marks in [
    ('P12',['ac','me3','ub']),('adult',NONCG+['ub','k36me2'])] for mark in marks]
ADJUST=BASE+['adult_'+f+'_response' for f in NONCG]
SETS={'U':[UK],'P':[PC],'K':[K3],'UP':[UK,PC],'UPK':[UK,PC,K3],
      'baseline':BASE,'baseline_U':BASE+[UK],'baseline_P':BASE+[PC],'baseline_UP':BASE+[UK,PC],
      'baseline_UPK':BASE+[UK,PC,K3],
      'adjust':ADJUST,'adjust_U':ADJUST+[UK],'adjust_P':ADJUST+[PC],'adjust_K':ADJUST+[K3],
      'adjust_UP':ADJUST+[UK,PC],'adjust_UK':ADJUST+[UK,K3],'adjust_PK':ADJUST+[PC,K3],
      'adjust_UPK':ADJUST+[UK,PC,K3]}
NEST=[('P','UP'),('U','UP'),('UP','UPK'),('baseline_P','baseline_UP'),('baseline_U','baseline_UP'),
      ('baseline_UP','baseline_UPK'),('adjust_PK','adjust_UPK'),('adjust_UK','adjust_UPK'),
      ('adjust_UP','adjust_UPK'),('adjust','adjust_UPK')]

def cohort():
    d=pd.read_parquet(CACHE/'axis25.parquet',use_threads=False)
    return d.loc[d.ncg.ge(10)].reset_index(drop=True)

def forecast_cv(d,sets,y,penalty=.02):
    """Train separate ridge models by subtracting chromosome sufficient statistics.
    Verify against standardized sklearn Ridge for the largest predictor set on one split.
    """
    features=list(dict.fromkeys(sum(sets.values(),[])))
    vals=d[features].to_numpy(dtype=float)
    assert np.isfinite(vals).all() and np.isfinite(y).all()
    names={k:np.array([features.index(f) for f in fs]) for k,fs in sets.items()}
    n=len(d); p=len(features)
    sums=vals.sum(axis=0); sy=y.sum(axis=0)
    xx=vals.T@vals; xy=vals.T@y
    predictions={k:np.full(y.shape,np.nan) for k in sets}
    chrom=d.chrom.to_numpy()
    for fold,c in enumerate(np.unique(chrom)):
        held=chrom==c
        count=n-held.sum()
        x=vals[held]
        mu=(sums-x.sum(axis=0))/count
        my=(sy-y[held].sum(axis=0))/count
        gram=xx-x.T@x-count*np.outer(mu,mu)
        rhs=xy-x.T@y[held]-count*np.outer(mu,my)
        # alpha=penalty*n_train after standardization. Constant columns map to zero.
        keep=np.diag(gram)>1.e-7
        reg=gram+np.diag(penalty*np.diag(gram))
        for k,ids in names.items():
            idx=ids[keep[ids]]
            beta=np.linalg.solve(reg[np.ix_(idx,idx)],rhs[idx])
            predictions[k][held]=(x[:,idx]-mu[idx])@beta+my
            if fold==0 and k==max(sets,key=lambda name:len(sets[name])):
                st=StandardScaler().fit(vals[~held][:,idx])
                benchmark=Ridge(alpha=penalty*count,solver='cholesky').fit(
                    st.transform(vals[~held][:,idx]),y[~held]).predict(st.transform(x[:,idx]))
                np.testing.assert_allclose(predictions[k][held],benchmark.reshape(held.sum(),-1),atol=1.e-7)
    assert all(np.isfinite(pred).all() for pred in predictions.values())
    return predictions

def benchmark(d,outcomes,sets=SETS,nest=NEST):
    names=list(outcomes)
    y=d[list(outcomes.values())].to_numpy(dtype=float)
    z=forecast_cv(d,sets,y)
    metrics=[];imp=[]
    for i,name in enumerate(names):
        est=pd.DataFrame({'chrom':d.chrom,'y':y[:,i],**{k:v[:,i] for k,v in z.items()}})
        for key in sets:
            metrics.append([name,key,len(d),r2_score(est.y,est[key]),spearmanr(est.y,est[key]).statistic])
        delta,_=compare(est,nest)
        imp.append(delta.assign(outcome=name))
    return (pd.DataFrame(metrics,columns=['outcome','model','n','q2','rho']),pd.concat(imp,ignore_index=True))

def grid(d,mark=UK,contact=PC,ngroup=5):
    z=d[['chrom','start','end','adult_ctrl','P13_ctrl','P13_change','adult_change',
         'both','never','flip','held','ncg','nref','genes_bp','islands_bp','atac_bp']].copy()
    z['U']=d[mark]
    z['PC']=d[contact]
    z['uq']=pd.qcut(z.U,ngroup,labels=False)+1
    z['pq']=pd.qcut(z.PC,ngroup,labels=False)+1
    for name in [*PANEL,'amount_term','composition_term',*MARKS_TEST]:
        field=f'adult_{name}'+('_response' if name not in ['amount_term','composition_term'] else '')
        z[name]=d[field]
    return z

def describe(z):
    intervals=[]
    for (qu,qp),v in z.groupby(['uq','pq']):
        row={'U_quintile':qu,'PC_quintile':qp,'bins':len(v),'Mb':len(v)*.025,'n_CG':int(v.ncg.sum()),
             'chromosomes':v.chrom.nunique(),'A_control':(v.adult_ctrl>0).sum(),'AtoB_marked':(v.both&v.flip).sum()}
        for c in ['U','PC','adult_ctrl','P13_ctrl','mc','hmc','total','fraction','composition_term','amount_term','k36me2','atac','ac']:
            row[c]=v[c].mean()
            row['median_'+c]=v[c].median()
            row['q25_'+c]=v[c].quantile(.25)
            row['q75_'+c]=v[c].quantile(.75)
        for name in PANEL:
            row['n_inc_'+name]=(v[name]>0).sum()
            row['n_dec_'+name]=(v[name]<0).sum()
            row['n_inc1_'+name]=(v[name]>1).sum()
            row['n_dec1_'+name]=(v[name]<-1).sum()
        row['n_both_up']=((v.mc>0)&(v.hmc>0)).sum()
        row['n_both_down']=((v.mc<0)&(v.hmc<0)).sum()
        intervals.append(row)
    return pd.DataFrame(intervals)

def marginal(d):
    groups={'all':np.ones(len(d),bool),'higher_CG':d.ncg.ge(100),'200_CG':d.ncg.ge(200),
        'A':d.adult_ctrl>0,'B':d.adult_ctrl<0,'no_gene':d.genes_bp==0,'no_island':d.islands_bp==0,
        'no_ATAC':d.atac_bp==0,'no_called_U':d.ub_bp==0,'has_U_fold':d.adult_H2AK119ub_fold.notna(),
        'marked':d.both,'marked_AtoB':d.both&d.flip,'never_marked':d.never,'unmarked_AtoB':d.never&d.flip,
        'P13_A_adult_A':(d.P13_ctrl>0)&(d.adult_ctrl>0),'P13_B_adult_B':(d.P13_ctrl<0)&(d.adult_ctrl<0),
        'avoid_chr6_chr8':~d.chrom.isin(['chr6','chr8'])}
    rows=[]
    for group,mask in groups.items():
        pairings={'base':(UK,PC,K3)}
        if group=='all':
            pairings.update(log=('adult_ub_logdiff',PC,'adult_k36me2_logdiff'),
                            rankPC=(UK,'adult_rankdiff',K3))
        if group=='has_U_fold': pairings['DiffBind']=('adult_H2AK119ub_fold',PC,K3)
        q=d.loc[mask]
        for spec,cols in pairings.items():
            chosen=q[[*cols,*[f'adult_{s}_response' for s in PANEL]]].copy()
            chosen.columns=['U','P','K',*PANEL]
            corr=chosen.corr(method='spearman')
            for k in ['U','P','K']:
                rows.append([group,spec,k,len(chosen),*corr.loc[k].to_list()])
    return pd.DataFrame(rows,columns=['cohort','spec','predictor','n','U','P','K',*PANEL])

def main():
    info()
    d=cohort()
    print('common CpG lower bound 10',len(d),d.ncg.sum())
    z=grid(d)
    compact=z[['chrom','start','end','ncg','U','PC','uq','pq','k36me2','mc','hmc','total','fraction']]
    tsv(compact,'axis25_minimal.tsv.gz')
    panel=describe(z)
    print(panel[['U_quintile','PC_quintile','bins','U','PC','adult_ctrl','mc','hmc','total','fraction','k36me2']].round(4).to_string(index=False))
    tsv(panel,'axis25_grid.tsv')
    corr=marginal(d)
    print(corr.round(3).to_string(index=False))
    tsv(corr,'axis25_rank.tsv')
    results=[];tests=[]
    populations=[('all',d),('100CG',d[d.ncg>=100]),('marked_AB',d[d.both&d.flip]),
        ('no_ub',d[d.ub_bp==0]),('non_genic',d[d.genes_bp==0]),
        ('no_CGI',d[d.islands_bp==0]),('no_open',d[d.atac_bp==0])]
    for name,frame in populations:
        m,q=benchmark(frame,{k:f'adult_{k}_response' for k in PANEL})
        results.append(m.assign(cohort=name));tests.append(q.assign(cohort=name))
        if name in ['all','marked_AB']:
            print(name,m.pivot(index='model',columns='outcome',values='q2').round(4).to_string())
    for sub in ['near','far','distal']:
        f=d.loc[d[sub+'_n']>=10]
        m,q=benchmark(f,{k:f'{sub}_{k}' for k in ['mc','hmc','total']})
        results.append(m.assign(cohort=sub));tests.append(q.assign(cohort=sub))
    tsv(pd.concat(results,ignore_index=True),'axis25_models.tsv')
    tsv(pd.concat(tests,ignore_index=True),'axis25_deltas.tsv')
if __name__=='__main__': main()
