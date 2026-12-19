# research/reviews/audit_methylation/shift_category_audit.py
"""Check whether the legacy 'A to B' and 'B to A' labels are sign crossovers."""
import argparse
from pathlib import Path
import pandas as pd
import numpy as np
from gst_legacy_overlap import TABLES

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--output',type=Path,required=True)
    args=p.parse_args()
    data=pd.read_table(TABLES/'compartment_gene_assignment.tsv')
    assert not data.gene_name.duplicated().any()
    d=data.copy()
    d['mut_pc1']=d.mean_ctrl_pc1+d.difference
    ctrl=np.where(d.mean_ctrl_pc1>0,'A', 'B')
    mut=np.where(d.mut_pc1>0,'A', 'B')
    d['point_state']=np.char.add(np.char.add(ctrl,'→'),mut)
    # Exact zero is operationally assigned B by the original ctrl convention.
    print("Zero control / mutant PC1", (d.mean_ctrl_pc1==0).sum(),(d.mut_pc1==0).sum())
    d['difference_threshold']=(d.adj_pvalue<.05)&(d.difference.abs()>.3)
    d['total_diff']=d.mc_diff+d.hmc_diff
    assert (d.difference_threshold == (d['shift']!='Stable')).all()
    rows=[]
    for (shift,state),s in d.groupby(['shift','point_state']):
        rows.append({'legacy_group':shift,'actual_sign_state':state,'n':len(s),
                     'mean_mc_pp':100*s.mc_diff.mean(),'mean_hmc_pp':100*s.hmc_diff.mean(),
                     'mean_total_pp':100*s.total_diff.mean(),'fraction_sig_pc1_diff':s.difference_threshold.mean()})
    t=pd.DataFrame(rows)
    t.to_csv(args.output/'compartment_shift_sign_crosswalk.tsv',sep='\t',index=False)
    print(t.to_string(index=False))
    d.to_csv(args.output/'compartment_shift_sign_records.tsv.gz',sep='\t',index=False)

if __name__=='__main__':
    main()
