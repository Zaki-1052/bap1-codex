# investigations/contacts/code/balance.py
"""Compare extremes under observed chromatin overlap with split control estimates."""
from common import *
from axes import cohort,UK,PC,K3,SEQ
from multi25 import metadata,library_model,CG_M
from scipy.special import expit
from scipy.linalg import qr
from scipy.stats import spearmanr
from itertools import product
import statsmodels.api as sm
import pyarrow as pa

pa.set_cpu_count(1);pa.set_io_thread_count(1)
MODES=['sequence','baseline','plus_changes']
EXPOSURES=['U','P']
BANDS=['1','5']
COLUMNS=['U_select','U_check','P_select','P_check']
PROTECTED=['adult_mc_response','adult_hmc_response','adult_total_response','adult_fraction_response']

def standardized(x):
    vals=x.to_numpy(dtype=float)
    assert np.isfinite(vals).all()
    sd=vals.std(axis=0)
    return pd.DataFrame((vals-vals.mean(axis=0))/np.where(sd>0,sd,1),columns=x.columns)

def balance(target,variables):
    x=standardized(variables)
    # Pivoted QR handles empty chromosomes or indicators with no variation.
    z=x.to_numpy()
    _,rr,piv=qr(z,mode='economic',pivoting=True)
    rank=int(np.sum(np.abs(np.diag(rr))>1.e-8))
    keep=piv[:rank]
    fit=sm.GLM(target,sm.add_constant(z[:,keep]),family=sm.families.Binomial()).fit(maxiter=150,tol=1.e-10)
    assert fit.converged
    e=np.asarray(fit.predict())
    w=np.where(target,1-e,e)
    u=w*target; v=w*~target
    u/=u.sum();v/=v.sum()
    initial=z[target].mean(axis=0)-z[~target].mean(axis=0)
    final=(u-v)@z
    assert np.max(np.abs(final))<1.e-6
    detail=pd.DataFrame({'feature':variables.columns,'before':initial,'after':final})
    return u,v,detail

def weight_design(d,raw,subject,band,held_pc,held_u,mode,extra=None):
    c=f'adult_ctrl_M{held_pc+1}'
    hi=1-held_u
    obs=d[[f'adult_lib{i}' for i in range(3) if i!=held_pc]].mean(axis=1)
    uk=d[f'adult_ub_half{hi}']
    ucut=pd.qcut(uk,5,labels=False)+1
    pcut=pd.qcut(obs,5,labels=False)+1
    target,control=(ucut,pcut) if subject=='U' else (pcut,ucut)
    used=target.isin([1,5])&control.eq(int(band))
    ix=np.flatnonzero(used)
    case=target.to_numpy()[used]==5
    group=d.loc[used]
    data=pd.DataFrame({'U_select':uk,'U_check':d[f'adult_ub_half{held_u}'],
                       'P_select':obs,'P_check':d[f'adult_lib{held_pc}']}).loc[used]
    ctrl=data['P_select'] if subject=='U' else data['U_select']
    held=data['P_check'] if subject=='U' else data['U_check']
    x=group[SEQ].copy()
    x['other_select']=ctrl
    x['other_check']=held
    if mode in ['baseline','plus_changes']:
        x['adult_pc_base']=raw.loc[used,c]
        x['early_pc_base']=group.P13_ctrl
        x['adult_ub_ctrl']=group[f'adult_ub_ctrlhalf{held_u}']
        x['early_ub_base']=group.P12_ub_baseline
        for mark in ['me3','ac','k36me2','k36me3','atac','ring']:
            x[mark]=group[f'adult_{mark}_baseline']
        x['early_me3']=group.P12_me3_baseline
        x['early_ac']=group.P12_ac_baseline
    if mode=='plus_changes':
        for mark in ['me3','ac','k36me2','k36me3','atac','ring']:
            x['d'+mark]=group[f'adult_{mark}_response']
    for k in ['other_select','other_check','adult_pc_base','early_pc_base','adult_ub_ctrl',
              'me3','ac','k36me2','k36me3','atac','log_nref','fraction_covered']:
        if k in x: x[k+'_sq']=x[k]**2
    if mode!='sequence':
        x['joint_pc_ub']=x.adult_pc_base*x.adult_ub_ctrl
        x['pc_context']=x.adult_pc_base*x.other_select
        x['active']=x.ac*x.atac
        x['pc_sign']=x.adult_pc_base.gt(0).astype(float)
    if extra is not None:
        assert extra.index.equals(d.index)
        assert not set(extra.columns).intersection(x.columns)
        x=pd.concat([x,extra.loc[used]],axis=1)
    chrom=pd.get_dummies(group.chrom,drop_first=True,dtype=float)
    x=pd.concat([x,chrom],axis=1)
    u,v,bal=balance(case,x)
    bal=bal.assign(subject=subject,band=band,held_pc=held_pc+1,held_u=held_u+1,mode=mode)
    values=pd.concat([data,group[PROTECTED+['adult_ctrl','P13_ctrl','adult_ub_baseline',K3,
         'adult_ac_response','adult_atac_response','adult_me3_response','P12_hmc_response',
         'P12_total_response','adult_total_batch1','adult_total_batch2','adult_fraction_batch1','adult_fraction_batch2']]],axis=1)
    rows=[]
    for nm in values:
        a=values[nm].to_numpy()
        rows.append([subject,band,held_pc+1,held_u+1,mode,nm,int(case.sum()),int((~case).sum()),
                     1/(u@u),1/(v@v),u.max(),v.max(),u@a,v@a,(u-v)@a])
    wh=np.zeros(len(d)); wl=np.zeros(len(d));wh[ix]=u;wl[ix]=v
    return wh,wl,bal,rows

def mean_effect(series,a,b):
    present=np.isfinite(series)
    x=series[present]; w1=a[present]; w0=b[present]
    return np.average(x,weights=w1)-np.average(x,weights=w0)

def population(d,raw,pilot,md,masks):
    outputs=[];support=[];samples=[];pilot_results=[]
    chrom=d.chrom.str[3:].astype(int).to_numpy()-1
    rng=np.random.default_rng(75895)
    boot=rng.multinomial(19,np.ones(19)/19,size=4000)
    for key,(a,b) in masks.items():
        subject,band,mode=key
        test=f'{subject}_within_{("U" if subject=="P" else "P")}{band}'
        np.testing.assert_allclose([a.sum(),b.sum()],[1,1])
        support.append([test,mode,(a>0).sum(),(b>0).sum(),1/(a@a),1/(b@b),np.minimum(a,b).sum()])
        def aggregate(y):
            top=np.bincount(chrom,weights=a*y,minlength=19)
            bot=np.bincount(chrom,weights=b*y,minlength=19)
            estimates=boot@top/(boot@np.bincount(chrom,weights=a,minlength=19))-boot@bot/(boot@np.bincount(chrom,weights=b,minlength=19))
            return np.quantile(estimates,[.025,.975])
        for (stage,mark),df in md.loc[md.stage.eq('adult')&md.mark.isin(CG_M)].groupby(['stage','mark']):
            y=raw[df.track].to_numpy()*100
            assert np.isfinite(y).all()
            v=(a-b)@y
            m=library_model(df,v)
            dcol=d[f'adult_{mark}_response'].to_numpy()
            np.testing.assert_allclose(m[0],(a-b)@dcol,atol=1.e-8)
            outputs.append([test,mode,mark,a@dcol,b@dcol,*m,*aggregate(dcol)])
            samples.extend([[test,mode,mark,r.track,r.batch,r.sex,r.condition,x] for r,x in zip(df.itertuples(),v,strict=True)])
        for name in ['wgc_delta_pool','wgc_delta_common','evc_delta_pool','emseq_CA','emseq_CAC','emseq_CC',
                     'wgbs_CA','wgbs_CAC','wgbs_CC']:
            effect=mean_effect(pilot[name].to_numpy(),a,b)
            pilot_results.append([test,mode,name,effect])
    for fname,records,extra in [
       ('balance_support',support,['n_high','n_low','eff_high','eff_low','arm_overlap']),
       ('balance_effects',outputs,['outcome','mean_high','mean_low','contrast','se','library_ci_low','library_ci_high','p','df','chrom_low','chrom_high']),
       ('balance_pilot',pilot_results,['outcome','contrast']),
       ('balance_samples',samples,['outcome','sample','batch','sex','genotype','contrast'])]:
        tab=pd.DataFrame(records,columns=['test','mode',*extra])
        tsv(tab,fname+'.tsv')
        if fname=='balance_effects': print(tab.round(4).to_string(index=False))
        if fname=='balance_support': print(tab.round(4).to_string(index=False))
        if fname=='balance_pilot': print(tab.pivot(index=['test','mode'],columns='outcome',values='contrast').round(3).to_string())

def main():
    info()
    d=cohort()
    tr,ev,md=metadata()
    raw=pd.read_parquet(CACHE/'multi25.parquet',use_threads=False).query('clean').reset_index(drop=True)
    for j in range(2):
        names=tr.loc[tr.stage.eq('adult')&tr.mark.eq('ub')&tr.condition.eq('ctrl'),'track'].tolist()[j::2]
        raw[f'adult_ub_ctrlhalf{j}']=raw[names].rank(axis=0,pct=True).mean(axis=1)*100
    raw=raw[raw.ncg>=10].reset_index(drop=True)
    assert raw[['chrom','start']].equals(d[['chrom','start']])
    for j in range(2): d[f'adult_ub_ctrlhalf{j}']=raw[f'adult_ub_ctrlhalf{j}']
    z=pd.read_parquet(CACHE/'pilot_tests.parquet',use_threads=False)
    assert z[['chrom','start']].equals(d[['chrom','start']])
    records=[];diagnostics=[];weights={}
    for subject,band,mode in product(EXPOSURES,BANDS,MODES):
        wh=[];wl=[]
        for p,u in product(range(3),range(2)):
            high,low,check,out=weight_design(d,raw,subject,band,p,u,mode)
            wh.append(high);wl.append(low);diagnostics.append(check);records.extend(out)
        weights[subject,band,mode]=(np.mean(wh,axis=0),np.mean(wl,axis=0))
        print(subject,band,mode,'finished')
    tsv(pd.concat(diagnostics,ignore_index=True),'balance_checks.tsv.gz')
    tab=pd.DataFrame(records,columns=['subject','band','held_pc','held_u','mode','metric','n_high','n_low','effective_high',
            'effective_low','max_weight_high','max_weight_low','mean_high','mean_low','contrast'])
    print(tab[(tab['mode']=='baseline')&tab.metric.isin(COLUMNS+PROTECTED)].groupby(['subject','band','metric']).contrast.agg(['mean','min','max']).round(4))
    tsv(tab,'balance_splits.tsv.gz')
    np.savez_compressed(CACHE/'weights.npz',**{'_'.join(k):np.array(v) for k,v in weights.items()})
    population(d,raw,z,md,weights)
if __name__=='__main__': main()
