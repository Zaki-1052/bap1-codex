#!/usr/bin/env python3
# investigations/contacts/code/restore_pairs.py
"""Recover both conditions for the historical ABC cohort using the local restoration table.

Use directly on a copy of the original table. This does not discover newly eligible pairs.
"""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd

KEY=['chr','start','end','TargetGene']
METRICS=['ABC.Score','ABC.Score.Numerator','activity_base','hic_contact_pl_scaled_adj','hic_contact']

def recover(source,changes):
    d=source.copy()
    assert d.columns.is_unique and not d.duplicated(KEY).any()
    assert not changes.duplicated(KEY).any()
    r=d[KEY].reset_index().merge(changes,on=KEY,how='inner',validate='one_to_one')
    d['restored_genotype']='neither'
    for g in ['WT','KO']:
        x=r[r.reinstated_condition.eq(g)]
        idx=x['index'].to_numpy()
        target=[m+'_'+g for m in METRICS]
        assert (d.loc[idx,target]==0).all().all()
        d.loc[idx,target]=x[METRICS].to_numpy()
        d.loc[idx,'restored_genotype']=g
        assert d[f'hic_contact_pl_scaled_adj_{g}'].gt(0).all()
        # These are the original lab flag definitions. A positive ABC Hi-C field
        # can include a replacement value after the ABC promoter QC step.
        d[f'hic_data_{g.lower()}']=d[f'hic_contact_{g}'].gt(0)
    d['has_hic_either']=d.hic_data_ko|d.hic_data_wt
    # Work in printed millionths so the >0.01 threshold respects six-decimal source scores.
    for metric,col in [('ABC.Score','delta_ABC'),('ABC.Score.Numerator','delta_unnorm')]:
        d[col]=(d[metric+'_KO']-d[metric+'_WT']).round(6)
    assert (d.restored_genotype!='neither').sum()==len(r)
    return d

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('input',type=Path,help='Original delta_abc_all_pairs.tsv or coordinate-matched subset')
    ap.add_argument('output',type=Path,help='New .tsv or .tsv.gz path. Must not already exist.')
    ap.add_argument('--changes',type=Path,default=Path(__file__).resolve().parents[1]/'results/abc_restored_pairs.tsv.gz')
    args=ap.parse_args()
    if args.output.exists(): raise FileExistsError(args.output)
    d=recover(pd.read_csv(args.input,sep='\t'),pd.read_csv(args.changes,sep='\t'))
    d.to_csv(args.output,sep='\t',float_format='%.6f',index=False,mode='x')
    print('saved',len(d),'pairs',d.restored_genotype.value_counts().to_dict())
if __name__=='__main__': main()
