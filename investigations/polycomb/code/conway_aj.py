# investigations/polycomb/code/conway_aj.py
"""Optional stopping point after 49 libraries, the entire E14 cohort.

This path is needed only when the six AEBP2/JARID2 files can be completed
but the separate TCF and PCL comparisons cannot. It reuses every original
window count and method. No TCF or PCL effect can be inferred here.
"""
import argparse

import numpy as np
import pandas as pd

from conway_counts import PROFILE,ROSTER,TAB,BINS,read,write,count_one,measured
from conway_matrix import calibration
from conway_contrasts import report
from conway_rates import estimate
from conway_specificity import run as challenge
from conway_trim import run as adapter
from conway_arm_response import run as group
from conway_windows import main as validate


def count():
    d=read(ROSTER)
    x=d[d.origin.eq('E14')].reset_index(drop=True)
    assert x.step.to_list()==list(range(49)) and x.equals(d.iloc[:49])
    assert x.cell.iloc[43:].to_list()==['aj']*3+['ajb']*3
    assert x.gsm.is_unique and set(x.input_gsm)<=set(x.gsm)
    prior=read(TAB/'conway_rescue_qc.tsv')
    assert len(prior)==43 and prior.gsm.to_list()==x.gsm.iloc[:43].to_list()
    peaks=read(TAB/'conway_peak_sources.tsv').set_index('gsm')
    grid=pd.read_parquet(BINS,use_threads=False)
    rows=[]
    for r in x.itertuples(index=False):
        check=count_one(grid,r,peaks)
        meta,_,blocks=measured(r)
        row={**meta,**check,'fly_min':min(blocks['fly']),'fly_max':max(blocks['fly']),
             'n_A':int(sum(blocks['auto'][::2])),'n_B':int(sum(blocks['auto'][1::2]))}
        rows.append(row)
    q=pd.DataFrame(rows)
    s=q.set_index('gsm',verify_integrity=True).loc[q.input]
    for field in ['gsm','mouse_only','fly_only','autosomes','unique_endpoints']:
        q['input_'+field]=q.input if field=='gsm' else s[field].to_numpy()
    assert q.fly_only.min()>0 and q.input_fly_only.min()>0
    q['mouse_to_fly']=q.mouse_only/q.fly_only
    q['control_ratio']=q.input_mouse_only/q.input_fly_only
    q['rx']=q.mouse_to_fly/q.control_ratio
    q['spike_support']=np.minimum(q.fly_only,q.input_fly_only)
    assert set(prior)==set(q)
    pd.testing.assert_frame_equal(prior,q.loc[:42,prior.columns],check_dtype=False,rtol=1.e-9,atol=1.e-10)
    write(q,TAB/'conway_aj_qc.tsv')
    print('Verified 43 previous and 6 additional E14 libraries. No TCF or PCL profile used.')


def main(task,width,mode):
    assert PROFILE=='full'
    if task=='contrast':
        report('aj',width,mode)
        return
    assert width==50 and mode=='all'
    if task=='counts':
        count()
        return
    steps={'matrix':calibration,'rates':estimate,'specificity':challenge,
           'trim':adapter,'arm_response':group,'windows':validate}
    steps[task]('aj')


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('stage',choices=['counts','matrix','rates','specificity','trim','arm_response','windows','contrast'])
    p.add_argument('--width',type=int,choices=[5,25,50,100],default=50)
    p.add_argument('--mode',choices=['all','distinct','half_A','half_B'],default='all')
    a=p.parse_args()
    main(a.stage,a.width,a.mode)
