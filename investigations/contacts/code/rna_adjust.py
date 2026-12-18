# investigations/contacts/code/rna_adjust.py
"""Does measured nuclear RNA absorb the compartment association?"""
from common import *
from axes import cohort,forecast_cv,benchmark,PC,K3,UK,ADJUST,BASE,SEQ
from age_models import EARLY_DNA, EP, EC
from scipy.stats import spearmanr
from sklearn.metrics import r2_score
from sklearn.ensemble import HistGradientBoostingRegressor
from prediction import compare
import pyarrow as pa
import argparse

pa.set_cpu_count(1);pa.set_io_thread_count(1)
STRUCT=ADJUST+[UK,K3]
HISTORY=STRUCT+EARLY_DNA+[EP]+EC
CURRENT_YS=['total','fraction','mc','hmc']

def inputs():
    d=cohort()
    raw=pd.read_parquet(CACHE/'rna25.parquet',use_threads=False)
    clean=pd.read_parquet(CACHE/'atac_mask.parquet',use_threads=False)
    for other in [raw,clean]:
        for col in ['start','end','chrom']: assert d[col].equals(other[col])
    r=raw.drop(columns=['chrom','start','end']).copy()
    r['cov_delta_activity']=r.cov_change*r.cov_mean
    r['cov_mean_sq']=r.cov_mean**2
    r['cov_fold_activity']=r.cov_logfold*r.cov_log
    r['cov_log_sq']=r.cov_log**2
    r['cov_size']=np.log1p(r.cov_count)
    r['cov_detected']=r.cov_count.gt(0).astype(int)
    cols=[c for c in clean if c.startswith('full_') and 'lib' not in c]
    cols+=['combined_n','combined_fraction','combined_total','ub_outside','kept_bp']
    d=pd.concat([d,r,clean[cols]],axis=1)
    assert not d.columns.duplicated().any()
    return d

def sets(d):
    local=[c for c in d if c.startswith('cov_') and c!='cov_count']
    other=[c for c in d if c.startswith(('te_','wb_','near_100_','near_500_','p12_','dev_'))]
    rna=local+other
    source=set(pd.read_parquet(CACHE/'rna25.parquet',use_threads=False).columns)
    assert set(other)<=source
    assert all(not name.endswith(('_fraction','_mc','_hmc','_total')) for name in rna)
    assert not d[rna].isna().any().any()
    assert len(rna)>45
    models={
       'RNA_local':local,
       'RNA_all':rna,
       'RNA_P':rna+[PC],
       'PC1':[PC],
       'base':STRUCT,
       'base_P':STRUCT+[PC],
       'base_RNA':STRUCT+rna,
       'base_RNA_P':STRUCT+rna+[PC],
       'base_RNA_P_noU':[f for f in STRUCT if f!=UK]+rna+[PC],
       'history_RNA':HISTORY+rna,
       'history_RNA_P':HISTORY+rna+[PC],
       'history_RNA_P_noU':[f for f in HISTORY if f!=UK]+rna+[PC]}
    comparisons=[('RNA_all','RNA_P'),('PC1','RNA_P'),('base','base_P'),('base','base_RNA'),
                 ('base_P','base_RNA_P'),('base_RNA','base_RNA_P'),('base_RNA_P_noU','base_RNA_P'),
                 ('history_RNA','history_RNA_P'),('history_RNA_P_noU','history_RNA_P')]
    return models,comparisons

def populations(d):
    n=d.cov_count
    f=d.full_n.ge(10)&d.full_fraction.notna()
    direct={k:f'adult_{k}_response' for k in CURRENT_YS}
    off={k:f'full_{k}' for k in CURRENT_YS}
    yield 'all',d,direct
    yield 'unmeasured',d[n.eq(0)],direct
    yield 'high_RNA',d[(n>=500)&d.wb_n.ge(1)],direct
    yield 'no_coding',d[d.clear_coding_0],direct
    yield 'no_gene',d[d.clear_all_0],direct
    yield 'gene_gap100',d[d.clear_all_100],direct
    yield 'unmeasured_gap',d[d.clear_all_0&n.eq(0)],direct
    yield 'no_ATAC',d[f],off
    yield 'no_ATAC_high_RNA',d[f&(n>=500)&d.wb_n.ge(1)],off
    yield 'no_ATAC_gene_gap100',d[f&d.clear_all_100],off
    yield 'no_ATAC_unmeasured_gap',d[f&d.clear_all_0&n.eq(0)],off
    yield 'no_ATAC_no_coding',d[f&d.clear_coding_0],off
    outside=d[f&d.kept_bp.ge(12500)].copy()
    outside[UK]=outside.ub_outside
    yield 'no_ATAC_remeasure_U',outside,off
    yield 'marked_switches',d[d.both&d.flip],direct

def residual_tests(q,m,y,label):
    # Cross-fitted residual association, each response and predictor estimated
    # with no use of the target chromosome's outcomes in training.
    cols=list(y.values())+[PC,UK]
    outcomes=q[cols].to_numpy()
    rows=[]
    for stage,base in [('RNA',m['RNA_all']),('baseRNA',m['base_RNA']),('historyRNA',m['history_RNA'])]:
        use=[x for x in base if x not in [PC,UK]]
        pred=forecast_cv(q,{'after':use},outcomes)['after']
        leftover=outcomes-pred
        for j,feature in enumerate([PC,UK],start=len(y)):
            for k,signal in enumerate(y):
                rows.append([label,stage,feature,signal,len(q),
                    spearmanr(outcomes[:,j],outcomes[:,k]).statistic,
                    spearmanr(leftover[:,j],leftover[:,k]).statistic,
                    np.corrcoef(leftover[:,j],leftover[:,k])[0,1]])
    return pd.DataFrame(rows,columns=['cohort','adjustment','x','outcome','n','raw_rho','residual_rho','residual_r'])

def linear():
    d=inputs()
    models,nest=sets(d)
    summary=[]; gains=[]; corr=[]
    tsv(pd.DataFrame([(k,v) for k,lst in models.items() for v in lst],columns=['model','feature']),'rna_adjust_variables.tsv')
    for label,q,y in populations(d):
        m,c=benchmark(q,y,models,nest)
        summary.append(m.assign(cohort=label));gains.append(c.assign(cohort=label))
        corr.append(residual_tests(q,models,y,label))
        print(label,len(q),m[m.outcome.eq('fraction')].q2.round(4).tolist())
    tsv(pd.concat(summary),'rna_adjust_models.tsv');tsv(pd.concat(gains),'rna_adjust_gains.tsv')
    tsv(pd.concat(corr),'rna_adjust_residual.tsv')

def nonlinear(label):
    d=inputs()
    models,nest=sets(d)
    # Use chromosome groups for this alternative model. Never split a chromosome.
    groups=['chr'+str(j) for j in range(1,20)]
    q,y=next((f,v) for name,f,v in populations(d) if name==label)
    pr={}
    records=[];changes=[]
    block=q.chrom.str[3:].astype(int).to_numpy()%5
    print('groups',np.bincount(block))
    for outcome in ['fraction','total']:
        target=q[y[outcome]].to_numpy()
        screen=['base','base_P','base_RNA','base_RNA_P','base_RNA_P_noU','history_RNA','history_RNA_P']
        est=q[['chrom','start']].assign(y=target)
        for model in screen:
            x=q[models[model]].to_numpy(dtype=float)
            predictions=np.zeros(len(q))
            for hold in range(5):
                test=block==hold; train=~test
                fit=HistGradientBoostingRegressor(max_iter=120,learning_rate=.075,
                       l2_regularization=1.,max_leaf_nodes=20,min_samples_leaf=120,
                       early_stopping=False,random_state=1171).fit(x[train],target[train])
                predictions[test]=fit.predict(x[test])
            est[model]=predictions
            score=r2_score(target,predictions)
            print(label,outcome,model,round(score,5))
            records.append([label,outcome,model,len(q),score,spearmanr(target,predictions).statistic])
        sub=[(a,b) for a,b in nest if a in screen and b in screen]
        dd,_=compare(est,sub)
        changes.append(dd.assign(cohort=label,outcome=outcome))
    tsv(pd.DataFrame(records,columns=['cohort','outcome','model','n','q2','rho']),f'rna_tree_{label}.tsv')
    tsv(pd.concat(changes),f'rna_tree_gains_{label}.tsv')

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('stage',choices=['linear','all','no_ATAC'])
    args=ap.parse_args()
    info()
    if args.stage=='linear': linear()
    else: nonlinear(args.stage)
