# investigations/contacts/code/balance_rna.py
"""Retest the overlap comparison after matching observed RNA and disjoint CG baselines."""
from common import *
from balance import weight_design, BANDS, EXPOSURES
from rna_adjust import inputs
from multi25 import metadata, library_model, CG_M
from itertools import product
import pyarrow as pa
pa.set_cpu_count(1);pa.set_io_thread_count(1)

RNA_LEVEL=['cov_mean','cov_log','cov_nonzero','cov_var','cov_mean_sq','cov_log_sq','cov_size','cov_detected',
           'near_100_mean','near_500_mean','wb_exp','wb_n','wb_nearExp','te_exp']
RNA_SHIFT=['cov_change','cov_logfold','cov_delta_activity','cov_fold_activity',
           'near_100_change','near_100_interaction','near_500_change','near_500_interaction',
           'wb_delta','wb_nearest','te_delta','te_nearest','p12_delta','dev_delta']

def effect(weights,y):
    u,v=weights
    return float(u@y),float(v@y),float((u-v)@y)

def fit():
    d=inputs()
    tr,ev,md=metadata()
    raw=pd.read_parquet(CACHE/'multi25.parquet',use_threads=False).query('clean').reset_index(drop=True)
    for j in range(2):
        names=tr.loc[tr.stage.eq('adult')&tr.mark.eq('ub')&tr.condition.eq('ctrl'),'track'].tolist()[j::2]
        raw[f'adult_ub_ctrlhalf{j}']=raw[names].rank(axis=0,pct=True).mean(axis=1)*100.
    raw=raw[raw.ncg>=10].reset_index(drop=True)
    assert raw[['chrom','start']].equals(d[['chrom','start']])
    for j in range(2): d[f'adult_ub_ctrlhalf{j}']=raw[f'adult_ub_ctrlhalf{j}']
    pilot=pd.read_parquet(CACHE/'pilot_tests.parquet',use_threads=False)
    assert pilot[['chrom','start']].equals(d[['chrom','start']])
    extra={'rna_level':RNA_LEVEL,'rna':RNA_LEVEL+RNA_SHIFT,'rna_markchanges':RNA_LEVEL+RNA_SHIFT,
           'dna_batch1':RNA_LEVEL+RNA_SHIFT+['adult_total_control2','adult_fraction_control2'],
           'dna_batch2':RNA_LEVEL+RNA_SHIFT+['adult_total_control1','adult_fraction_control1']}
    summaries=[];sample=[];split=[];balance=[];meta=[];saved={}
    for mode,fields in extra.items():
        score='plus_changes' if mode=='rna_markchanges' else 'baseline'
        for subject,band in product(EXPOSURES,BANDS):
            test=subject+'_within_'+('U' if subject=='P' else 'P')+band
            arms=[]
            for p,u in product(range(3),range(2)):
                high,low,bal,_=weight_design(d,raw,subject,band,p,u,score,d[fields])
                balance.append(bal.assign(mode=mode))
                arms.append(np.stack([high,low]))
                for m in CG_M:
                    label=(f'adult_{m}_'+mode[4:]) if mode.startswith('dna_') else f'adult_{m}_response'
                    split.append([test,mode,p+1,u+1,m,*effect((high,low),d[label].to_numpy())])
            a,b=np.mean(arms,axis=0)
            saved[test+'_'+mode]=np.stack([a,b])
            meta.append([test,mode,1/(a@a),1/(b@b),np.minimum(a,b).sum()])
            for mark in CG_M:
                frame=md[(md.stage=='adult')&(md.mark==mark)]
                if mode.startswith('dna_'):
                    frame=frame[frame.batch.eq(mode[-1])]
                values=raw[frame.track.to_list()].to_numpy()*100
                yh=a@values;yl=b@values
                m=frame.condition.eq('mut').to_numpy()
                stats=(library_model(frame,yh-yl) if sum(m)>2 else [
                    (yh-yl)[m].mean()-(yh-yl)[~m].mean(),*[np.nan]*5])
                summaries.append([test,mode,mark,yh[m].mean()-yh[~m].mean(),yl[m].mean()-yl[~m].mean(),*stats])
                sample.extend([[test,mode,mark,row.track,row.condition,row.batch,row.sex,yy,zz] for row,yy,zz in zip(
                    frame.itertuples(),yh,yl,strict=True)])
            for mark in ['full_fraction','full_total','full_hmc','full_mc']:
                v=d[mark].to_numpy()
                ok=d.full_n.ge(10).to_numpy()&np.isfinite(v)
                summaries.append([test,mode,mark,*effect((a[ok]/a[ok].sum(),b[ok]/b[ok].sum()),v[ok]),*[np.nan]*5])
            for mark in ['emseq_CAC','wgbs_CAC','wgc_delta_pool','evc_delta_pool']:
                v=pilot[mark].to_numpy();ok=np.isfinite(v)
                summaries.append([test,mode,mark,*effect((a[ok]/a[ok].sum(),b[ok]/b[ok].sum()),v[ok]),*[np.nan]*5])
            print(mode,test,'ESS',round(1/(a@a)),round(1/(b@b)))
    tsv(pd.concat(balance,ignore_index=True),'balance_RNA_checks.tsv.gz')
    tsv(pd.DataFrame(split,columns=['test','mode','held_PC','held_U','outcome','high','low','contrast']),'balance_RNA_folds.tsv')
    tsv(pd.DataFrame(sample,columns=['test','mode','outcome','sample','condition','batch','sex','high','low']),'balance_RNA_samples.tsv')
    tsv(pd.DataFrame(meta,columns=['test','mode','eff_high','eff_low','overlap']),'balance_RNA_support.tsv')
    tab=pd.DataFrame(summaries,columns=['test','mode','outcome','mean_high','mean_low','contrast','se','lo','hi','p','df'])
    # For the batch-specific tests the outcomes were computed using only the specified
    # held batch. Exclude the off-peak and pilot rows, which use both batches.
    tab=tab.loc[~tab['mode'].str.startswith('dna_')|tab.outcome.isin(CG_M)]
    tsv(tab,'balance_RNA_effects.tsv')
    print(tab.loc[tab.outcome.isin(CG_M)].pivot(index=['test','mode'],columns='outcome',values='contrast').round(3).to_string())
    np.savez_compressed(CACHE/'rna_weights.npz',**saved)
if __name__=='__main__':
    info()
    fit()
