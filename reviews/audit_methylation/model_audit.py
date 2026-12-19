# research/reviews/audit_methylation/model_audit.py
"""Inspect model specification differences in sections 23, 24, 25, and 62."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
from sklearn.metrics import roc_auc_score
from gst_legacy_overlap import ROOT, TABLES, DOWNSTREAM
from compartment_audit import batch_variables

HIST = ["k27me3","k27ac","k119ub","atac","k4me3","k36me3","k27me1"]


def ols_r2(frame,target,features):
    x=np.column_stack([np.ones(len(frame)),frame[features]])
    y=frame[target].to_numpy()
    beta=np.linalg.lstsq(x,y,rcond=None)[0]
    return 1-np.mean((y-x@beta)**2)/np.var(y)


def section62(out):
    import pyarrow as pa
    pa.set_cpu_count(1);pa.set_io_thread_count(1)
    path=ROOT/'work/retained/noncg/legacy/signals.parquet'
    chrom=[k+'_lfc' for k in HIST]
    cg=['cg_mc_lfc','cg_hmc_lfc']
    cols=['prior_Fold']+chrom+cg
    t=pd.read_parquet(path,columns=cols,use_threads=False).dropna()
    rows=[]
    for name,features in [('legacy_mC_only',cg[:1]),('corrected_both_CG',cg),('chromatin_only',chrom),('full',cg+chrom)]:
        rows.append({'model':name,'n':len(t),'R2':ols_r2(t,'prior_Fold',features),'predictors':','.join(features)})
    r=pd.DataFrame(rows)
    r.to_csv(out/'section62_corrected_predictor_sets.tsv',sep='\t',index=False)
    a=r.set_index('model').R2
    assert abs(a.legacy_mC_only-.01276139891693)<1e-9
    for label,c in [('legacy_unequal',a.legacy_mC_only),('corrected_equal',a.corrected_both_CG)]:
        print(label,'CG unique',a.full-a.chromatin_only,'chrom unique',a.full-c,
              'shared',c+a.chromatin_only-a.full,'unexplained',1-a.full)
    print(r.to_string(index=False))


def logistic_aucs(df,target,formulas):
    rows=[]
    y=df[target].astype(float).to_numpy()
    assert set(y)=={0,1}
    for label,features in formulas.items():
        x=df[features].to_numpy(float)
        assert np.isfinite(x).all()
        sd=x.std(axis=0)
        assert (sd>0).all()
        x=np.column_stack([np.ones(len(x)),(x-x.mean(axis=0))/sd])
        result=sm.GLM(y,x,family=sm.families.Binomial()).fit()
        assert result.converged
        rows.append({'model':label,'n':len(df),'n_positive':int(y.sum()),
                     'AUC':roc_auc_score(y,x@result.params),
                     'standardized_coefficients':','.join(f'{a}={b:.6g}' for a,b in zip(features,result.params[1:]))})
    return rows


def section23_and_24(out):
    a=pd.read_table(TABLES/'baseline_hmc_predictor_all_genes.tsv').dropna(subset=['wt_hmc','gb_ctrl_signal','significant'])
    print("§23 published features",len(a),"positive",a.significant.sum())
    formulas={'baseline_hmc':['wt_hmc'],'baseline_K119ub':['gb_ctrl_signal'],
              'both':['wt_hmc','gb_ctrl_signal']}
    r=pd.DataFrame(logistic_aucs(a,'significant',formulas))
    r.to_csv(out/'section23_model_reproduction.tsv',sep='\t',index=False)
    assert abs(r.AUC.iloc[0]-.76173150735596)<1e-5
    d=pd.read_table(TABLES/'dnmt3a_feature_matrix.tsv')
    formulas={'baseline_K119ub_and_ATAC_and_density':['k119ub','atac_count','cpg_density'],
              'baseline_hmc_and_ATAC':['baseline_hmc','atac_count'],
              'baseline_K119ub_only':['k119ub'],
              'full':['k119ub','atac_count','cpg_density','baseline_mc','baseline_hmc','log_gene_length','log_expression']}
    rd=pd.DataFrame(logistic_aucs(d,'hyper_dmr',formulas))
    rd.to_csv(out/'section24_model_reproduction.tsv',sep='\t',index=False)
    assert abs(rd.AUC.iloc[0]-.696446578644949)<1e-5
    assert abs(rd.AUC.iloc[1]-.793058872674363)<1e-5
    print(rd.to_string(index=False))

    # Common coordinate join and opposite-batch control fractions avoid using
    # the same control observations to define the continuous outcome and DNA
    # starting measurement. This is a sensitivity analysis of the baseline
    # predictors, not a new causal model or a DMR call.
    source=pd.read_table(ROOT/'research/investigations/spatial/legacy/adult_genes.tsv.gz')
    source=batch_variables(source).rename(columns={'name':'gene','chrom':'chr'})
    keys=['gene','chr','start','end']
    q=d.merge(source,on=keys,how='inner',validate='one_to_one')
    q=q[q.analysis].copy()
    k119=pd.read_table(DOWNSTREAM/'data/k119ub_gene_signal.tsv').rename(columns={'symbol':'gene'})
    q=q.merge(k119[['gene','gb_log2fc']],on='gene',validate='one_to_one')
    required=['k119ub','atac_count','cpg_density','gb_log2fc']+[f'{var}_{m}_b{b}' for var in ['ctrl','delta'] for m in ['mc','hmc'] for b in [1,2]]
    q=q.dropna(subset=required)
    rows=[]
    for target_batch in (1,2):
        target=f'delta_mc_b{target_batch}'
        for predictor_batch in (1,2):
            h=f'ctrl_hmc_b{predictor_batch}'
            m=f'ctrl_mc_b{predictor_batch}'
            for name,features in [('baseline_K119ub+density+ATAC',['k119ub','cpg_density','atac_count']),
                                  ('relative_K119ub_change+density+ATAC',['gb_log2fc','cpg_density','atac_count']),
                                  ('baseline_hmC+ATAC',[h,'atac_count']),
                                  ('baseline_CG+ATAC',[h,m,'atac_count']),
                                  ('baseline_CG+ATAC+K119ub_change',[h,m,'atac_count','gb_log2fc'])]:
                rows.append({'target_batch':target_batch,'predictor_batch':predictor_batch,
                             'population':'clean matched old feature genes with finite relative K119ub',
                             'model':name,'n':len(q),'R2':ols_r2(q,target,features)})
    pd.DataFrame(rows).to_csv(out/'section24_batch_split_continuous.tsv',sep='\t',index=False)
    print(pd.DataFrame(rows).to_string(index=False))

    exact=pd.read_table(out/'GST_no_mC_count_reanalysis.tsv')
    cols=['edge_q_mc','edge_q_hmc','edge_q_modc','edge_q_share','total_inside_q_1']
    rows=[]
    for label,sub in [('all_recovered',exact),('clean_autosomal',exact[exact.analysis==True])]:
        for col in cols:
            rows.append({'population':label,'quantity':col,'n_candidates':len(sub),
                         'n_finite_test':sub[col].notna().sum(),'n_pass_0.05':(sub[col]<.05).sum()})
    pd.DataFrame(rows).to_csv(out/'GST_no_mC_count_model_summary.tsv',sep='\t',index=False)
    print(pd.DataFrame(rows).to_string(index=False))

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--output',type=Path,required=True)
    args=p.parse_args()
    section62(args.output)
    section23_and_24(args.output)
if __name__=='__main__':
    main()
