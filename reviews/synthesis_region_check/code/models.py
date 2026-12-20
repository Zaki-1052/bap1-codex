# reviews/synthesis_region_check/code/models.py
"""Refit primary 25 kb predictions with scikit-learn and distinguish RNA changes from levels."""
from concurrent.futures import ThreadPoolExecutor
from itertools import product
import numpy as np
import pandas as pd
from scipy.stats import t, spearmanr
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import LeaveOneGroupOut

from shared import ALL, D, panel, calculate, pilot_panel, table, emit

RAW=table(D/'model_terms.tsv')
RAW=RAW[RAW['mode']=='raw'].set_index('model')
BASE=RAW.loc['added_histone_U','X1'].split(',')
UB=['adult_ub_raw','P12_ub_raw']
PC=['adult_change','P13_change']
RNA=sorted(set(BASE)-set(RAW.loc['added_RNA','X0'].split(',')))
RNA_CHANGE=[s for s in RNA if s.endswith(('_change','_delta')) or s in {'cov_logfold','cov_act','cov_logact'}]
assert len(BASE)==len(set(BASE)) and len(RNA)==23 and len(RNA_CHANGE)==10
assert set(UB)==set(BASE)-set(RAW.loc['added_histone_U','X0'].split(','))
assert set(PC)==set(BASE)-set(RAW.loc['added_architecture','X0'].split(','))
assert not set(BASE)&{'all_CAC_diff','adult_T','adult_share','emseq_CAC','wgbs_CAC'}
OUTCOMES=['adult_T','adult_share','all_CAC_diff']
PREDICT=[]
FOLDS=[]
SCORES=[]
KEYS=[]

def design(z):
    return z.assign(cov_mean_sq=z.cov_mean**2,cov_log_sq=z.cov_log**2,cov_size=np.log1p(z.cov_count),
                    cov_act=z.cov_change*z.cov_mean,cov_logact=z.cov_logfold*z.cov_log)

def run_fit(z,pop,targets,pairs):
    # Each specification is evaluated on the same 19 chromosome folds within a population.
    configs=sorted({tuple(sorted(columns)) for _,a,b in pairs for columns in [a,b]})
    feats=sorted(set().union(*configs))
    assert not set(feats)&set(targets)
    assert z.chrom.nunique()==19
    x=np.ascontiguousarray(z[feats].to_numpy(float))
    y=np.ascontiguousarray(z[targets].to_numpy(float))
    assert np.isfinite(x).all() and np.isfinite(y).all()
    designs={cfg:[feats.index(k) for k in cfg] for cfg in configs}
    folds=list(LeaveOneGroupOut().split(x,y,z.chrom))
    assert len(folds)==19

    def train(indices):
        train_idx,test_idx=indices
        group=z.chrom.iloc[test_idx].unique().item()
        scaler=StandardScaler().fit(x[train_idx])
        train=scaler.transform(x[train_idx])
        test=scaler.transform(x[test_idx])
        crit={}
        for cfg,cols in designs.items():
            # Training rows only define center, scale, penalty and intercept.
            fit=Ridge(alpha=.02*len(train_idx),solver='cholesky')
            fit.fit(train[:,cols],y[train_idx])
            pred=fit.predict(test[:,cols])
            crit[cfg]=np.square(pred-y[test_idx]).sum(0)
        den=np.square(y[test_idx]-y.mean(0)).sum(0)
        return group,den,crit

    with ThreadPoolExecutor(max_workers=3) as ex:
        details=list(ex.map(train,folds))
    denom=np.vstack([v for _,v,_ in details])
    np.testing.assert_allclose(denom.sum(0),np.square(y-y.mean(0)).sum(0),rtol=1e-12)
    for label,small,big in pairs:
        assert set(small)<set(big)
        a=tuple(sorted(small))
        b=tuple(sorted(big))
        KEYS.append([pop,label,','.join(a),','.join(b)])
        lost=np.vstack([d[a] for _,_,d in details])
        gained=np.vstack([d[b] for _,_,d in details])
        for j,target in enumerate(targets):
            s0=1-lost[:,j].sum()/denom[:,j].sum()
            s1=1-gained[:,j].sum()/denom[:,j].sum()
            d=s1-s0
            dif=lost[:,j]-gained[:,j]
            jk=(dif.sum()-dif)/(denom[:,j].sum()-denom[:,j])
            half=t.ppf(.975,18)*np.sqrt(18)*jk.std()
            key=[pop,label,target]
            SCORES.append(key+[len(y),s0,s1,d,d-half,d+half,(dif>0).sum()])
            for k,(c,_,_) in enumerate(details):
                FOLDS.append(key+[c,lost[k,j],gained[k,j],denom[k,j]])
    print(pop,len(pairs),'comparisons',len(configs),'fits per fold',len(y),'bins')

def omit(terms,drop):
    return [f for f in terms if f not in drop]

def primary(x):
    comps=['added_histone_U','added_U','added_u','added_architecture','added_RNA','added_K36','added_activity',
           'added_acetylation','added_PC','added_earlyPC']
    pairs=[(k,RAW.loc[k,'X0'].split(','),RAW.loc[k,'X1'].split(',')) for k in comps]
    for dropped,label in [(RNA,'no_RNA'),(RNA_CHANGE,'RNA_levels')]:
        covs=omit(BASE,dropped)
        pairs.extend([('add_PC_given_'+label,omit(covs,PC),covs),
                      ('add_U_given_'+label,omit(covs,UB),covs),
                      ('add_RNA_change_given_'+label if dropped==RNA_CHANGE else 'add_RNA_given_PC',covs,BASE)])
    run_fit(x,'full',OUTCOMES,pairs)
    pairs=[(k,RAW.loc[k,'X0'].split(','),RAW.loc[k,'X1'].split(',')) for k in ['added_both_U_after_CAC','added_CAC']]
    pairs.extend([('add_RNA_changes_given_CAC',omit(BASE,RNA_CHANGE)+['all_CAC_diff'],BASE+['all_CAC_diff']),
                  ('add_PC_given_CAC',omit(BASE,PC)+['all_CAC_diff'],BASE+['all_CAC_diff'])])
    run_fit(x,'full_CAC',OUTCOMES[:2],pairs)

def pilot(x,levels=False,no_k36=False):
    terms=[k for k in BASE if not (no_k36 and 'k36' in k)]
    pop='pilot' if not no_k36 else 'pilot_without_k36'
    if levels:
        assert not no_k36
        pop='pilot_independent_baseline'
    doses={'pilot_em':['emseq_CAC'],'pilot_wg':['wgbs_CAC'],'pilots':['emseq_CAC','wgbs_CAC'],
           'CC':['emseq_CC','wgbs_CC'],'merged':['all_CAC_diff'],
           'pilots_drop3139':['emseq_CAC_without3139','wgbs_CAC_without3139'],
           'retain_em_drop_wg3139':['emseq_CAC','wgbs_CAC_without3139']}
    if levels or no_k36:
        doses={k:v for k,v in doses.items() if k in ['pilots','merged']}
    for target in (['F1','F2'] if levels else ['F']):
        extra=[]
        if levels:
            ref={'F1':'F2','F2':'F1'}[target]
            extra=[ref+'_T_ctrl',ref+'_share_ctrl']
        full=terms+extra
        low=omit(full,UB)
        pairs=[('Ub',low,full),('PC',omit(full,PC),full),('RNA_change',omit(full,RNA_CHANGE),full)]
        for k,dose in doses.items():
            pairs.extend([('Ub_after_'+k,low+dose,full+dose),(k+'_after_Ub',full,full+dose)])
        ys=[target+'_T',target+'_share']
        if target=='F':
            ys+=['F1_T','F1_share','F2_T','F2_share']
        run_fit(x,pop,ys,pairs)

def test(scores):
    refs=table(D/'linear_results.tsv')
    refs=refs[refs['mode'].eq('raw')&refs.cohort.eq('all')]
    dis=table(D/'disjoint_predictions.tsv')
    dis=dis[dis.cohort.eq('all')]
    output=[]
    for case,ours,old,expected in [
             ('primary',scores[scores.panel.isin(['full','full_CAC'])],refs,34),
             ('pilots',scores[scores.panel.eq('pilot')],dis[dis.setting.eq('standard')],22),
             ('no_K36',scores[scores.panel.eq('pilot_without_k36')],dis[dis.setting.eq('remove_K36')],10)]:
        joined=ours.merge(old,on=['comparison','outcome'],validate='1:1',suffixes=('_new','_old'))
        assert len(joined)==expected,(len(joined),expected)
        for field in ['n','before','after','delta','genome_lo','genome_hi','better']:
            gap=(joined[field+'_new']-joined[field+'_old']).abs()
            # Original uses a rounded t multiplier.
            tol=1e-8 if field in ['genome_lo','genome_hi'] else 1e-10
            assert gap.max()<tol,(case,field,gap.max())
            output.append([case,field,len(joined),gap.max(),tol])
    return pd.DataFrame(output,columns=['source','metric','comparisons','max_abs_error','tolerance'])

def readout(z):
    r=[]
    for subset,x in [('all',z),('male_baseline',z.loc[z.M_T_ctrl.between(80,90)&z.M_share_ctrl.between(5,15)])]:
        for a,b in product(['all_CAC_diff','emseq_CAC','wgbs_CAC','all_CC_diff','emseq_CC',
                            'adult_ub_raw','P13_change','adult_change','cov_change'],
                           ['adult_T','adult_share','F_T','F_share','F_H','F_M']):
            rho=spearmanr(x[a],x[b]).statistic
            pearson=x[a].corr(x[b])
            r.append([subset,a,b,len(x),pearson,rho])
    return pd.DataFrame(r,columns=['population','x','y','n','pearson','spearman'])

if __name__=='__main__':
    z=design(calculate(panel()))
    z=z[z.valid].reset_index(drop=True)
    primary(z)
    w=pilot_panel(z)
    pilot(w)
    pilot(w,no_k36=True)
    pilot(w,levels=True)
    names=['panel','comparison','outcome']
    results=pd.DataFrame(SCORES,columns=names+['n','before','after','delta','genome_lo','genome_hi','better'])
    check=test(results)
    correlations=readout(w)
    print(results[(results.outcome.isin(['adult_T','adult_share','F_T','F_share']))].pivot(
        index=['panel','comparison'],columns='outcome',values='delta').round(5).to_string())
    print(correlations.query("population=='all' and y=='F_share'").round(5).to_string(index=False))
    assert not results.duplicated(names).any()
    emit(check,'refit_checks.tsv')
    emit(results,'model_gains.tsv')
    emit(correlations,'metric_sensitivity.tsv')
    emit(pd.DataFrame(FOLDS,columns=names+['chrom','smaller_sse','larger_sse','sst']),'refit_chrom.tsv')
    emit(pd.DataFrame(KEYS,columns=['panel','comparison','smaller','larger']).drop_duplicates(),'variables.tsv')
