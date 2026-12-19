# research/reviews/audit_methylation/emseq_handoff_audit.py
"""Check the newer EM-seq §60_02 denominator and its own published handoff."""
from pathlib import Path
import argparse
import pandas as pd
import numpy as np
from scipy.stats.contingency import odds_ratio
from gst_legacy_overlap import ROOT, TABLES

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--output',type=Path,required=True)
    out=p.parse_args().output
    d=ROOT/'repos/emseq-repo/results/sections/60_mecp2'
    data=pd.read_table(d/'60_02_gene_universe.tsv')
    handoff=pd.read_table(d/'mecp2_no_meth_genes.tsv')
    assert set(handoff.gene_name)==set(data.loc[data.group=='MeCP2_only','gene_name'])
    assert len(handoff)==59
    data["k119_signal"]=data.k119ub_gb_log2fc.gt(0).where(data.k119ub_gb_log2fc.notna())
    data["k119_peak"]=((data.k119ub_fdr<.05)&(data.k119ub_fold>0)).where(data.k119ub_fdr.notna()&data.k119ub_fold.notna())
    rows=[]
    selections=[('published_three_groups',data.group!='mCH_only','all'),
                ('all_GST_and_mCH_tested',data.gene_name.notna(),'all'),
                ('mCH_below_q_only',~data.mch_sig,'all'),
                ('mCH_below_q_GST_gain_only',(~data.mch_sig)&(data.mecp2_direction!='Lost'),'Gained'),
                ('mCH_below_q_GST_loss_only',(~data.mch_sig)&(data.mecp2_direction!='Gained'),'Lost')]
    for name,mask,direction in selections:
        for marker in ['k119_signal','k119_peak']:
            z=data[mask&data[marker].notna()]
            a=z.group=='MeCP2_only'
            if direction!='all': a &= z.mecp2_direction==direction
            b=z[marker].astype(bool)
            t=np.asarray([[(a&b).sum(),(a&~b).sum()],[(~a&b).sum(),(~a&~b).sum()]])
            odds=odds_ratio(t)
            ci=odds.confidence_interval()
            rows.append({'population':name,'quantity':marker,
                         'focal_positive':t[0,0],'focal_total':t[0].sum(),
                         'background_positive':t[1,0],'background_total':t[1].sum(),
                         'OR':odds.statistic,'CI_low':ci.low,'CI_high':ci.high})
    tab=pd.DataFrame(rows)
    tab.to_csv(out/'emseq_60_02_denominator_sensitivity.tsv',sep='\t',index=False)
    print(tab.to_string(index=False))
    gt=pd.read_table(TABLES/'diffbind_gene_level_all_marks.tsv')
    g=handoff.merge(gt,left_on='gene_name',right_on='gene',how='left',validate='one_to_one')
    report={'focal_N':len(g),'mCH_median_control_from_universe':data.loc[data.group=='MeCP2_only','mch_ctrl'].median(),
            'mCH_point_abs_gt1pp':(g.mch_diff.abs()>.01).sum(),'GST_gain': (g.mecp2_direction=='Gained').sum(),
            'GST_loss':(g.mecp2_direction=='Lost').sum(),'legacy_CG_available':g.mc_q.notna().sum(),
            'legacy_CG_5mC_sig':(g.mc_q<.05).sum(),'legacy_CG_5hmC_sig':(g.hmc_q<.05).sum(),
            'legacy_any_CG_sig':((g.mc_q<.05)|(g.hmc_q<.05)).sum()}
    pd.DataFrame([report]).to_csv(out/'emseq_60_02_focal_summary.tsv',sep='\t',index=False)
    print(report)

if __name__=='__main__':
    main()
