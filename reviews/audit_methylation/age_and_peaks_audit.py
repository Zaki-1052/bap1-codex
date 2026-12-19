# research/reviews/audit_methylation/age_and_peaks_audit.py
"""Audit Fig 4 peak annotation and age-fold claims on the retained tables."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow as pa
from gst_legacy_overlap import ROOT, DOWNSTREAM, PEAKS, TABLES


def annotation_group(t):
    # This follows the broad ChIPseeker patterns printed in legacy §75.
    return np.select(
        [t.str.startswith('Promoter'), t.str.startswith(('Exon','5\' UTR','3\' UTR')),
         t.str.startswith('Intron'), t.str.startswith('Downstream'), t.str.startswith('Distal Intergenic')],
        ['Promoter','Exon/UTR','Intron','Downstream','Distal Intergenic'], default='Other')


def read_age(label):
    d=pd.read_table(DOWNSTREAM/'peaks'/f'MeCP2_{label}_adultvsyoung_diffbind_results.txt')
    assert ((d.end-d.start+1)==d.width).all()
    d=d.rename(columns={'seqnames':'chr'})
    assert not d.duplicated(['chr','start','end']).any()
    # Empirical direction check. Fold is model-based, not always exactly the
    # difference of transformed group concentrations; sign can occasionally differ.
    d['adult_over_young']=-d.Fold
    agrees=(np.sign(d.adult_over_young)==np.sign(d.Conc_adult-d.Conc_young)).mean()
    print(label,'age orientation sign consistency',agrees)
    d['status']=np.select([(d.FDR<.05)&(d.adult_over_young>0),(d.FDR<.05)&(d.adult_over_young<0)],['up','down'],'below_threshold')
    return d


def pair_overlaps(ctrl, mut):
    """Replicate the original first overlapping mutant peak for every control."""
    rows=[]
    for chrom,c in ctrl.groupby('chr',sort=False):
        m=mut[mut.chr==chrom]
        # Summit widths can overlap only a few neighbors. Use sorted starts,
        # search a safe window based on the longest mutant interval in this
        # chromosome, then choose the first in source-file order.
        s=m.sort_values('start',kind='stable')
        starts=s.start.to_numpy();ends=s.end.to_numpy();idx=s.index.to_numpy()
        max_width=int((ends-starts+1).max()) if len(s) else 0
        if not len(s):
            continue
        left=np.searchsorted(starts,c.start.to_numpy()-max_width+1,side='left')
        right=np.searchsorted(starts,c.end.to_numpy(),side='right')
        for q,l,r,begin in zip(c.index,left,right,c.start,strict=True):
            candidates=idx[l:r][ends[l:r]>=begin]
            if len(candidates):
                rows.append((q,candidates.min(),len(candidates)))
    return pd.DataFrame(rows,columns=['ctrl_row','mut_row','n_mut_overlaps'])


def summarize_pairs(g,label):
    c=g['c_age'].to_numpy();m=g['m_age'].to_numpy()
    d=m-c
    return {'population':label,'n_pairs':len(g),'median_ctrl_log2_age_fold':np.median(c),
            'median_mut_log2_age_fold':np.median(m),'median_paired_log2_difference':np.median(d),
            'mean_paired_log2_difference':np.mean(d),'mut_more_positive':(d>0).sum(),
            'ctrl_more_positive':(d<0).sum(),'equal':(d==0).sum(),
            'median_paired_fold_ratio_linear':2**np.median(d),
            'ratio_of_median_log2_values':np.median(m)/np.median(c) if np.median(c)!=0 else np.nan}


def age_compare(out):
    a,b=read_age('ctrl'),read_age('mut')
    summary=[]
    for label,d in [('control',a),('mutant',b)]:
        for cat,s in d.groupby('status'):
            summary.append({'genotype':label,'status':cat,'n_peak':len(s),'N_tested':len(d),'fraction':len(s)/len(d)})
    pd.DataFrame(summary).to_csv(out/'age_count_denominators.tsv',sep='\t',index=False)
    keys=['chr','start','end']
    exact=a[keys+['adult_over_young','status','FDR']].merge(b[keys+['adult_over_young','status','FDR']],
          on=keys,how='inner',suffixes=('_ctrl','_mut'),validate='one_to_one')
    exact=exact.rename(columns={'adult_over_young_ctrl':'c_age','adult_over_young_mut':'m_age'})
    print('Exact common coordinates',len(exact),'of',len(a),len(b))
    joint=pd.crosstab(exact.status_ctrl,exact.status_mut)
    joint.to_csv(out/'age_status_exact_joint.tsv',sep='\t')
    results=[summarize_pairs(exact,'all_exact_common')]
    for cat,sel in [('both_up',(exact.status_ctrl=='up')&(exact.status_mut=='up')),
                    ('either_up',(exact.status_ctrl=='up')|(exact.status_mut=='up')),
                    ('ctrl_up_only',(exact.status_ctrl=='up')&(exact.status_mut!='up')),
                    ('mut_up_only',(exact.status_mut=='up')&(exact.status_ctrl!='up')),
                    ('neither_up',(exact.status_ctrl!='up')&(exact.status_mut!='up'))]:
        results.append(summarize_pairs(exact[sel],f'exact_{cat}'))
    c=a[a.status=='up'];m=b[b.status=='up']
    pairs=pair_overlaps(c,m)
    x=pairs.join(c.add_prefix('c_'),on='ctrl_row').join(m.add_prefix('m_'),on='mut_row')
    x=x.rename(columns={'c_adult_over_young':'c_age','m_adult_over_young':'m_age'})
    print("Legacy overlaps",len(x),"unique mut rows",x.mut_row.nunique(),"ctrl rows with >1 mut hit",(x.n_mut_overlaps>1).sum())
    assert len(x)==7305,len(x)
    old=pd.read_table(TABLES/'77_shared_peak_fold_comparison.tsv')
    # Archive likely ordered by query/subject source index. Compare medians and
    # sorted paired effect vectors to avoid changing the overlap definition.
    assert np.allclose(np.sort(x.c_age),np.sort(old.ctrl_fold))
    assert np.allclose(np.sort(x.m_age),np.sort(old.mut_fold))
    print('Legacy exact coordinate count',((x.c_start==x.m_start)&(x.c_end==x.m_end)).sum())
    results.append(summarize_pairs(x,'legacy_overlap_both_up'))
    exact.to_csv(out/'age_exact_common.tsv.gz',sep='\t',index=False)
    x[['c_chr','c_start','c_end','m_chr','m_start','m_end','c_age','m_age','n_mut_overlaps']].to_csv(
        out/'age_legacy_overlap_pairs.tsv.gz',sep='\t',index=False)
    pd.DataFrame(results).to_csv(out/'age_paired_fold_sensitivity.tsv',sep='\t',index=False)
    print(pd.DataFrame(results).to_string(index=False))


def local_peak_checks(out):
    p=pd.read_table(PEAKS/'MeCP2_annotated.txt')
    p['status']=np.select([(p.FDR<.05)&(p.Fold>0),(p.FDR<.05)&(p.Fold<0)],['up','down'],'below_threshold')
    p['feature']=annotation_group(p.annotation)
    d=pd.crosstab(p.feature,p.status).reset_index()
    d['total']=d[['up','down','below_threshold']].sum(axis=1)
    d['fraction_tested']=d.total/d.total.sum()
    d['up_rate']=d.up/d.total
    d['down_rate']=d.down/d.total
    d['fraction_of_gains']=d.up/d.up.sum()
    d['fraction_of_losses']=d.down/d.down.sum()
    d.to_csv(out/'GST_peak_annotation_denominators.tsv',sep='\t',index=False)
    print(d.to_string(index=False))
    # Use the exact 359 §67 annotated symbols and query the existing separate
    # local non-CG measurements at their associated significant GST gain peaks.
    candidates=set(pd.read_table(TABLES/'65_mecp2_bound_no_methylation_genes.tsv').gene)
    up=p[(p.status=='up')&p.SYMBOL.isin(candidates)].copy()
    # 1-based, closed DiffBind input becomes zero-based half-open for the
    # independent nonCG query.
    up['chr']=up.seqnames;up['start']=up.start-1
    pa.set_cpu_count(1)
    pa.set_io_thread_count(1)
    a=pd.read_parquet(ROOT/'research/investigations/noncg/results/GST401_inputs.parquet',use_threads=False,
          columns=['chr','start','end','Fold','group','CAC_delta','CA_delta','adult_mCG_diff','adult_hCG_diff','overlap_K119ub'])
    z=up[['SYMBOL','chr','start','end','Fold']].merge(a,on=['chr','start','end'],how='left',
       suffixes=('_archive','_noncg'),validate='one_to_one')
    assert np.allclose(z.Fold_archive[z.Fold_noncg.notna()],z.Fold_noncg.dropna())
    assert (z.group.dropna()=='up').all()
    z.to_csv(out/'GST_no_mC_candidate_gain_peaks_CAC.tsv.gz',sep='\t',index=False)
    rows=[]
    for name,sub in [('all_assigned_gain_peaks',z),('available_noncg_autosomal_noncre',z[z.Fold_noncg.notna()])]:
        u=sub[sub.CAC_delta.notna()]
        rows.append({'population':name,'n_peaks':len(sub),'n_candidate_symbols':sub.SYMBOL.nunique(),
                     'n_peaks_with_CAC':len(u),'n_symbols_with_CAC':u.SYMBOL.nunique(),
                     'positive_CAC':(u.CAC_delta>0).sum(),'CAC_delta_gt5pp':(u.CAC_delta>5).sum(),
                     'mean_CAC_delta_pp':u.CAC_delta.mean(),'median_CAC_delta_pp':u.CAC_delta.median(),
                     'symbols_with_any_CAC_gain':u.loc[u.CAC_delta>0,'SYMBOL'].nunique()})
    pd.DataFrame(rows).to_csv(out/'GST_no_mC_candidate_CAC_summary.tsv',sep='\t',index=False)
    print(pd.DataFrame(rows).to_string(index=False))


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--output',type=Path,required=True)
    args=p.parse_args()
    local_peak_checks(args.output)
    age_compare(args.output)

if __name__=='__main__':
    main()
