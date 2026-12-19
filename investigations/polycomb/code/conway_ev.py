# investigations/polycomb/code/conway_ev.py
"""Complete EV-only E14 comparison under the revised closeout scope.

Use the original independent non-vector WT peak definitions. No activated
or rescued clone ChIP signal is filled in for the missing quantitative
acetylation adjustment. Only measured and paired EV libraries are used.
"""
import argparse
import warnings

import numpy as np
import pandas as pd

from branches import weigh,BalanceFailure,PerfectSeparationWarning
from conway_counts import PROFILE,ROSTER,BINS,count_one,measured
from conway_matrix import Panel,calibration,spearmanr
from conway_contrasts import choose,outcome
from conway_specificity import contrast_scores
from conway_arm_response import run as arms
from conway_trim import audit
from conway_windows import main as recount
from helpers import TAB,read,write

NAME='ev'


def counts(n):
    assert n in [13,14]
    x=read(ROSTER).iloc[:n]
    assert x.step.tolist()==list(range(n))
    assert x.cell.tolist()==['vec_wt']*7+['vec_ko']*(n-7)
    assert x.gsm.is_unique and set(x.input_gsm)<=set(x.gsm)
    peaks=read(TAB/'conway_peak_sources.tsv').set_index('gsm')
    grid=pd.read_parquet(BINS,use_threads=False)
    records=[]
    for r in x.itertuples(index=False):
        check=count_one(grid,r,peaks)
        info,_,blocks=measured(r)
        assert info['selected']==2000000 and info['source_md5']==r.md5
        records.append({**info,**check,'fly_min':min(blocks['fly']),'fly_max':max(blocks['fly']),
             'n_A':int(sum(blocks['auto'][::2])),'n_B':int(sum(blocks['auto'][1::2]))})
        print('Checked',r.gsm,r.title,info['autosomes'],info['fly_only'],flush=True)
    q=pd.DataFrame(records)
    keep=['gsm','mouse_only','fly_only','autosomes','unique_endpoints']
    z=q.merge(q[keep].add_prefix('input_'),left_on='input',right_on='input_gsm',validate='m:1',how='left')
    assert z.input_gsm.equals(z.input) and z.fly_only.min()>0 and z.input_fly_only.min()>0
    z['mouse_to_fly']=z.mouse_only/z.fly_only
    z['control_ratio']=z.input_mouse_only/z.input_fly_only
    z['rx']=z.mouse_to_fly/z.control_ratio
    z['spike_support']=z[['fly_only','input_fly_only']].min(axis=1)
    if n==13:
        assert z.gsm.eq('GSM5315895').sum()==1
        z['paired']=~z.gsm.eq('GSM5315895')
    else:
        z['paired']=True
    write(z,TAB/'conway_ev_available.tsv')
    use=z[z.paired].reset_index(drop=True)
    prior=read(TAB/'conway_pilot_qc.tsv')
    pd.testing.assert_frame_equal(prior,use.loc[:1,prior.columns],check_dtype=False,rtol=1.e-9,atol=1.e-10)
    write(use,TAB/'conway_ev_qc.tsv')
    print('Available',n,'active analytic samples',len(use),'minimum fly support',z.spike_support.min())


def design(p,method,which):
    if method=='raw':
        return pd.DataFrame(index=p.d.index)
    base=['gc_prop','cg_log','island','genic','coding','promoter','wt_ac','wt_me3']
    if method!='no_ub':
        base.append('wt_ub')
    x=p.d[base].astype(float).copy()
    for k in ['gc_prop','cg_log']:
        x[k+'_sq']=x[k]**2
    def add(cell,mark):
        linear,logged=p.terms(cell,mark)
        for j in range(linear.shape[1]):
            key=f'{cell}_{mark}_{j}'
            x[key]=linear[:,j]
            x[key+'_log']=logged[:,j]
    if method!='no_ub':
        for c in ['vec_wt','vec_ko']:
            add(c,'ub')
    if method in ['input','initial']:
        for c in ['vec_wt','vec_ko']:
            add(c,'input')
    if method=='initial':
        a,b=p.terms('vec_wt','di')
        x['other_control']=a[:,1-which]
        x['other_control_log']=b[:,1-which]
        x['other_control_sq']=b[:,1-which]**2
    out=pd.concat([x,pd.get_dummies(p.d.chrom,dtype=float,drop_first=True)],axis=1)
    assert np.isfinite(out.to_numpy()).all() and out.columns.is_unique
    return out


def configurations(mode,width):
    for region in ['active_upper','intergenic_upper','active_all']:
        yield region,'local','actual'
        if mode!='all' or width!=50:
            continue
        for rule in ['input','initial','raw']:
            yield region,rule,'actual'
        if region=='active_all':
            yield region,'no_ub','actual'
        if region=='active_upper':
            for alt in ['exchange','baseline_replicates','perturbed_replicates']:
                yield region,'local',alt
    if width==50 and mode=='all':
        for region in ['active_calibrated','clean_all','intergenic_all']:
            yield region,'local','actual'


def fit(p,mask,values,method,j):
    select=values[:,j];check=values[:,1-j]
    a,b=np.quantile(select[mask],[.25,.75])
    if b<=a:
        raise BalanceFailure('Overlapping thresholds')
    h=mask&(select>=b);l=mask&(select<=a)
    use=h|l
    x=design(p,method,j)
    with warnings.catch_warnings():
        warnings.simplefilter('error',PerfectSeparationWarning)
        u,v,diagnostics=weigh(h[use],x[use].reset_index(drop=True))
    if min(1./(u@u),1./(v@v))<20:
        raise BalanceFailure('Fewer than 20 effective positions')
    w=np.zeros((len(p.d),2));w[use]=np.column_stack([u,v])
    q=w[:,0]-w[:,1]
    z=p.change('EV','ub').mean(axis=1)
    if method not in ['raw','no_ub']:
        np.testing.assert_allclose(q@z,0.,atol=1.e-7)
    info=dict(n=int(mask.sum()),cut1=a,cut3=b,upper=h.sum(),lower=l.sum(),
            ess_high=1./(u@u),ess_low=1./(v@v),
            max_smd=diagnostics.weighted_smd.abs().max() if len(diagnostics) else 0.,
            selection_contrast=q@select,repeat=q@check,ub_change=q@z,
            check_correlation=spearmanr(select[mask],check[mask]).statistic,
            check_independent=method!='initial')
    return w,info


def run(width,mode):
    p=Panel(NAME,width,mode)
    assert set(p.meta.cell)=={'vec_ko','vec_wt'} and len(p.meta) in [12,14]
    ref=choose(p)
    scores=contrast_scores(p,'EV')
    support=[];records=[];effects=[];samples=[];missing=[];sources=[]
    for region,method,setting in configurations(mode,width):
        model=method if setting=='actual' else setting
        key=dict(phase=NAME,width=width,mode=mode,selection=region,model=model)
        mask=np.asarray(ref[region],dtype=bool)
        parts=[]
        required=2 if setting in ['actual','exchange'] else 1
        for j in range(required):
            try:
                w,z=fit(p,mask,scores[setting],method,j)
            except (BalanceFailure,PerfectSeparationWarning) as err:
                missing.append(dict(**key,split=j+1,reason=str(err)))
                continue
            support.append(dict(**key,split=j+1,**z))
            parts.append(w)
            ix=np.flatnonzero(w.sum(axis=1)>0)
            row=pd.DataFrame(dict(row=ix,high=w[ix,0],low=w[ix,1])).assign(**key,split=j+1)
            if model=='local' and region in ['active_upper','intergenic_upper']:
                records.append(row)
            if width==50 and mode=='all':
                sources.append(row)
        if len(parts)!=required:
            continue
        w=np.mean(parts,axis=0)
        try:
            r,b=outcome(p,w,np.ones(len(w),dtype=bool),dict(**key,population='all'))
        except BalanceFailure as err:
            missing.append(dict(**key,split=0,reason=str(err)))
            continue
        effects.extend(r);samples.extend(b)
        print('Assessed',region,model,'windows',mask.sum(),'assignments',len(parts),flush=True)
    prefix=f'conway_ev_{width}_{mode}_'
    error=pd.DataFrame(missing) if missing else pd.DataFrame(columns=['selection','model','split','reason'])
    write(error,TAB/(prefix+'unsupported.tsv'))
    response=pd.DataFrame(effects)
    write(pd.DataFrame(support),TAB/(prefix+'assignments.tsv'))
    write(pd.concat(records,ignore_index=True),TAB/(prefix+'sites.tsv.gz'))
    if sources:
        write(pd.concat(sources,ignore_index=True),TAB/(prefix+'all_weights.tsv.gz'))
    write(response,TAB/(prefix+'effects.tsv.gz'))
    write(pd.DataFrame(samples),TAB/(prefix+'samples.tsv.gz'))
    t=response[(response.mark=='tri')&(response['summary']=='ratio')&(response.contrast=='EV')]
    print(t[['selection','model','n_site','estimate','chr_low','chr_high']].round(4).to_string(index=False))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('step',choices=['counts','calibration','model','arms','windows','trim'])
    p.add_argument('--profiles',type=int,choices=[13,14])
    p.add_argument('--width',type=int,choices=[25,50,100],default=50)
    p.add_argument('--mode',choices=['all','distinct','half_A','half_B'],default='all')
    a=p.parse_args()
    assert PROFILE=='full'
    if a.step=='counts':
        assert a.profiles
        counts(a.profiles)
    elif a.step=='model':
        run(a.width,a.mode)
    elif a.step=='calibration':
        calibration(NAME)
    elif a.step=='arms':
        arms(NAME)
    elif a.step=='windows':
        recount(NAME)
    else:
        audit(Panel(NAME,50))
