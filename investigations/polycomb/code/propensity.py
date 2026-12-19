# investigations/polycomb/code/propensity.py
"""Predict adult H3K27me3 level and response at the original 4,752 active H2Aub gains.

Separate information from healthy reference tissue and Bap1 control groups
from observed mutant responses. Hold out a whole chromosome for each fit.
The case set itself already requires an H2Aub gain and control activity.
"""
import argparse
import hashlib

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.linear_model import Ridge
from sklearn.metrics import roc_auc_score
from sklearn.preprocessing import StandardScaler
import pyarrow as pa

from helpers import AUTO,TAB,hash_file,read,write
from me1_forecast import signals
from me1_within import delta
from specificity_panel import FOLDER

pa.set_cpu_count(1)
pa.set_io_thread_count(1)
PRIMARY=TAB/'rebalance'
STAGES=['normal','ub']
SEED=920014
SAMPLES=5000
LAMBDA=.03
TOP=.15
EXTERNAL=[a+'_'+b+'_adj' for a in ['P7','P21'] for b in ['H3K27ac','H3K36me2','H3K36me3','H3K9me3','H3K27me3']]
TAG=['mutant','difference']
EVENTS=['new_site','gain','loss','above','below','uncertain','untested']


def normal_windows(d):
    tab=read(TAB/'laas_all_regions.tsv.gz',usecols=['chrom','start','end','landmark','part',*EXTERNAL])
    ref=pd.read_parquet(FOLDER/'public_windows.parquet',columns=['landmark','part','clean'],use_threads=False)
    assert tab.landmark.equals(ref.landmark) and tab.part.equals(ref.part)
    tab['clean']=ref.clean
    selected=tab[tab.landmark.str.startswith('ub_')].set_index('landmark',verify_integrity=True).loc[d.landmark]
    assert selected.clean.all() and selected.part.eq('center').all()
    np.testing.assert_array_equal(selected.chrom,d.chrom)
    np.testing.assert_array_equal(selected.end-selected.start,4000)
    assert np.max(abs(d.center.to_numpy()-selected.start.to_numpy()-2000))<=500
    return selected[EXTERNAL].reset_index(drop=True)


def placements(stage):
    inventory=read(PRIMARY/'inventory.tsv')
    for entry in inventory.itertuples(index=False):
        assert entry.sha256==hash_file(PRIMARY/entry.name)
    d=pd.read_parquet(PRIMARY/'d.parquet',use_threads=False)
    assert len(d)==4752 and d.landmark.is_unique and set(d.chrom)==set(AUTO)
    assert d.direction.eq('gain').all() and d.epi_ac.all() and not d.epi_me3.any()
    with np.load(PRIMARY/'arrays.npz',allow_pickle=False) as z:
        np.testing.assert_array_equal(z['landmark'],d.landmark)
        x=z['adult_log']
        y=z['early_log']
        assert x.shape==y.shape==(4752,2,4)
        d['early_control']=y[:,0,:].mean(axis=1)
        d['early_change']=(y[:,1,:]-y[:,0,:]).mean(axis=1)
        for lab,field in [('ac','ac_log'),('me1','m'),('k36','k')]:
            v=z[field]
            d[lab+'_base']=v[:,0,:].mean(axis=1)
            d[lab+'_response']=(v[:,1,:]-v[:,0,:]).mean(axis=1)
    np.testing.assert_allclose(d['k36_response'],d.k36me2_change,atol=1.e-8)
    d['masked_sq']=d.hidden**2
    if stage=='normal':
        d['ub_base']=d.ub_c
        d['ub_response']=d.ub_d
    else:
        s,n,v=signals(d,'ub','map30')
        assert v.shape==(len(d),12)
        assert s.condition.tolist()==['ctrl']*6+['mut']*6
        q=np.log2(v+.25)
        d['ub_base']=q[:,:6].mean(axis=1)
        d['ub_response']=delta(q)
    s,n,v=signals(d,'normal','map30')
    assert s.condition.tolist()==['P12','P12','P94','P94']
    assert v.shape==(len(d),4)
    p=np.log2(v+.25)
    for key,idx in [('P12',[0,1]),('P94',[2,3])]:
        d['normal_'+key]=p[:,idx].mean(axis=1)
        for j,i in enumerate(idx,1):
            d[f'normal_{key}_{j}']=p[:,i]
    d=pd.concat([d,normal_windows(d)],axis=1)
    assert d.columns.is_unique
    cases=read(TAB/'raw_adult_site_map30.tsv.gz').set_index('landmark').loc[d.landmark].reset_index()
    assert cases.new_site.sum()==54 and cases.gain.sum()==1897
    np.testing.assert_array_equal(cases.center,d.center)
    np.testing.assert_array_equal(cases.chrom,d.chrom)
    np.testing.assert_array_equal(cases.new_site,d.relative_new)
    assert (cases.end-cases.start).eq(4001).all()
    reference=read(TAB/'joint_sites_all.tsv.gz').set_index('landmark').loc[d.landmark]
    previous=(reference.early.eq(3)&reference.k36.eq(1)).to_numpy()
    assert previous.sum()==694 and cases.new_site.to_numpy()[previous].sum()==41
    d['joint_rule']=previous
    # Recreate the raw outcome matrix independently, without the exported logs.
    s=read(TAB/'raw_adult_samples.tsv').sort_values(['condition','rep'])
    a=read(TAB/'raw_adult_active_map30.tsv.gz').set_index('landmark').loc[d.landmark,s.key].to_numpy()
    obs=np.log2(a/s.map30.to_numpy()[None,:]*1.e6+.25).reshape(x.shape)
    np.testing.assert_allclose(obs,x,atol=1.e-10)
    print(stage,'verified mapped adult measurements, healthy stages, keys and prior rule',flush=True)
    return d,x,cases


def families():
    seq=['gc','lnref','lntss','lntss_coding','protein_body','cgi','hidden','masked_sq']
    normal=['normal_P12','normal_P94']
    base=['ub_base','ac_base','k36_base','me1_base','atac_c','ring_c','z_c','pc_c','initial_rna','window_ctrl',
          'early_control','e_ub_c','e_ac_c','e_pc_c']
    follow=['ub_response','ac_response']
    m=['me1_response']
    k=['k36_response']
    p12=['early_change']
    external=seq+EXTERNAL+normal
    ctrl=external+base
    mid=ctrl+follow
    options={'sequence':seq,'normal_me1':seq+normal,'granule':seq+EXTERNAL,'normal':external,
         'control':seq+base,'no_normal_me1':seq+EXTERNAL+base,'combined':ctrl,
         'ub_ac':mid,'ub_ac_early':mid+p12,'ub_ac_k36':mid+k,'ub_ac_me1':mid+m,
         'ub_ac_both':mid+m+k,'early_k36':mid+p12+k,'early_me1':mid+p12+m,'complete':mid+p12+k+m,
         'two_responses':p12+k,'P12':p12,'K36me2':k,'K27me1':m}
    assert all(len(v)==len(set(v)) for v in options.values())
    assert not {key for v in options.values() for key in v if key.startswith(('adult','me3_'))}
    return options


def differences():
    return [('sequence','normal_me1'),('sequence','granule'),('granule','normal'),('normal','combined'),
            ('control','combined'),('no_normal_me1','combined'),('combined','ub_ac'),('ub_ac','ub_ac_early'),
            ('ub_ac','ub_ac_k36'),('ub_ac','ub_ac_me1'),('ub_ac','ub_ac_both'),
            ('ub_ac_early','early_k36'),('ub_ac_early','early_me1'),('ub_ac_early','complete'),
            ('early_k36','complete'),('early_me1','complete'),('ub_ac_both','complete'),
            ('K36me2','two_responses'),('P12','two_responses'),('two_responses','complete')]


def response(y,indices):
    z=y[:,:,indices].mean(axis=2)
    return np.column_stack([z[:,1],z[:,1]-z[:,0]])


def folds(d,y):
    mapping={'all':[0,1,2,3],'A':[0,1],'B':[2,3]}
    for a,b in [('all','all'),('A','B'),('B','A')]:
        train=response(y,mapping[a]);test=response(y,mapping[b])
        assert train.shape==test.shape==(len(d),2)
        yield a,b,train,test


def transform(d,q,test):
    # Empirical percentile ranks of the independent input-adjusted IP tracks
    # are estimated using training chromosomes only. Equal values split ties.
    x=d[q].to_numpy(dtype=float,copy=True)
    assert np.isfinite(x).all()
    for key in EXTERNAL:
        j=q.index(key)
        ref=np.sort(x[~test,j])
        a=np.searchsorted(ref,x[:,j],side='left')
        b=np.searchsorted(ref,x[:,j],side='right')
        x[:,j]=(a+b)*.5/len(ref)
        assert 0<=x[:,j].min()<=x[:,j].max()<=1.
    return x


def estimate(x,train,is_test):
    scaler=StandardScaler().fit(x[~is_test])
    model=Ridge(alpha=LAMBDA*(~is_test).sum(),solver='cholesky')
    model.fit(scaler.transform(x[~is_test]),train[~is_test])
    yh=model.predict(scaler.transform(x[is_test]))
    return yh,model.coef_


def empirical_auc(y,score,chrom,draw):
    use=np.flatnonzero(y)
    against=np.flatnonzero(~y)
    diff=score[use,None]-score[against][None,:]
    signed=(diff>0).astype(float)+.5*(diff==0)
    matrix=np.zeros((19,19))
    for j,index in enumerate(use):
        matrix[chrom[index]]+=np.bincount(chrom[against],weights=signed[j],minlength=19)
    n=np.bincount(chrom[use],minlength=19)
    m=np.bincount(chrom[against],minlength=19)
    boot=((draw@matrix)*draw).sum(axis=1)/((draw@n)*(draw@m))
    assert np.isfinite(boot).all()
    value=roc_auc_score(y,score)
    np.testing.assert_allclose(value,matrix.sum()/len(use)/len(against),atol=1.e-10)
    return value,boot


def categorical(selected,positive,chrom,draw):
    assert len(selected)==len(positive)==len(chrom)
    cases=selected&positive
    n=selected.sum()
    other=(~selected)&positive
    assert cases.sum()+other.sum()==positive.sum()
    def size(mask):
        return draw@np.bincount(chrom[mask],minlength=19)
    h=size(cases);l=size(other)
    a=size(selected);b=size(~selected)
    assert min(a.min(),b.min())>0
    diff=h/a-l/b
    total=h+l
    share=np.divide(h,total,out=np.full_like(h,np.nan,dtype=float),where=total>0)
    full=(h>0)&(l>0)
    rr=np.array([])
    if full.mean()>=.975:
        rr=(h[full]/a[full])/(l[full]/b[full])
    def bounds(z):
        if len(z)==0:
            return [np.nan,np.nan]
        return np.quantile(z,[.025,.975])
    dlo,dhi=bounds(diff);rlo,rhi=bounds(rr)
    high_frac=cases.sum()/n
    low_frac=other.sum()/(len(selected)-n)
    info=dict(high=n,low=len(selected)-n,high_count=cases.sum(),low_count=other.sum(),
              high_fraction=high_frac,low_fraction=low_frac,difference=high_frac-low_frac,
              difference_low=dlo,difference_high=dhi,ratio=high_frac/low_frac if low_frac>0 else np.nan,
              ratio_low=rlo,ratio_high=rhi,valid_ratio_draws=full.sum(),captured=cases.sum()/positive.sum() if positive.sum() else np.nan)
    return info,share


def main(stage):
    d,y,events=placements(stage)
    options=families()
    fields=list(dict.fromkeys(sum(options.values(),[])))
    chrom=pd.Index(AUTO).get_indexer(d.chrom)
    assert chrom.min()>=0 and all(np.bincount(chrom)>0)
    draw=np.random.default_rng(SEED).multinomial(19,np.ones(19)/19,size=SAMPLES)
    prefix='propensity_'+stage+'_'
    earlier=d.joint_rule.to_numpy()
    cases=events.new_site.to_numpy()
    prior,prev=categorical(earlier,cases,chrom,draw)
    assert prior['high']==694 and prior['high_count']==41
    quality=[];scores=[];rates=[];checks=[];slopes=[];performance=[]
    keep=d[['landmark','chrom','center','held','joint_rule',*fields,'normal_P12_1','normal_P12_2','normal_P94_1','normal_P94_2']].copy()
    keep=pd.concat([keep,events[EVENTS]],axis=1)
    assert keep.columns.is_unique
    write(keep,TAB/(prefix+'inputs.tsv.gz'))
    groups=[dict(model=k,feature=field,rank_training=field in EXTERNAL) for k,v in options.items() for field in v]
    write(pd.DataFrame(groups),TAB/(prefix+'features.tsv'))
    count=int(np.round(TOP*len(d)))
    assert count==713
    # Integer counts can generate exact ties. A fixed hash of the key
    # breaks only such ties without using the order of the peak list.
    tie=np.array([hashlib.sha256(k.encode()).hexdigest() for k in d.landmark])
    assert np.unique(tie).size==len(d)
    for source,target,train,test in folds(d,y):
        estimates={name:np.full_like(test,np.nan) for name in options}
        means=np.full_like(test,np.nan)
        for i,c in enumerate(AUTO):
            mask=chrom==i
            x=transform(d,fields,mask)
            means[mask]=train[~mask].mean(axis=0)
            for name,cols in options.items():
                order=[fields.index(k) for k in cols]
                yh,coef=estimate(x[:,order],train,mask)
                estimates[name][mask]=yh
                for j,tag in enumerate(TAG):
                    slopes.extend(dict(training=source,testing=target,omitted=c,model=name,target=tag,
                          feature=f,coefficient=v) for f,v in zip(cols,coef[j],strict=True))
        assert np.isfinite(means).all()
        for j,tag in enumerate(TAG):
            outcome=test[:,j]
            bench=np.bincount(chrom,weights=(means[:,j]-outcome)**2)
            assert bench.sum()>0.
            bootstrap=draw@bench
            traces=pd.DataFrame(dict(landmark=d.landmark,chrom=d.chrom,training=source,testing=target,target=tag,
                                     baseline=means[:,j],observed=outcome))
            comparisons={}
            for name,z in estimates.items():
                key=dict(training=source,testing=target,target=tag,model=name)
                score=z[:,j]
                assert np.isfinite(score).all()
                traces[name]=score
                squared=np.bincount(chrom,weights=(outcome-score)**2)
                err=1.-squared.sum()/bench.sum()
                b=1.-(draw@squared)/bootstrap
                lower,upper=np.quantile(b,[.025,.975])
                mae=np.abs(outcome-score).mean()
                checks.extend(dict(**key,chrom=c,n=(chrom==i).sum(),sse=squared[i],null=bench[i])
                              for i,c in enumerate(AUTO))
                auc,curve=empirical_auc(cases,score,chrom,draw)
                a,bound=np.quantile(curve,[.025,.975])
                selected=np.lexsort((tie,-score))
                threshold=score[selected[count-1]]
                tied=score==threshold
                top=np.zeros(len(d),dtype=bool);top[selected[:count]]=True
                included=(top&tied).sum()
                fixed=(cases&(score>threshold)).sum()
                possible_min=fixed+max(0,included-(tied&~cases).sum())
                possible_max=fixed+min(included,(tied&cases).sum())
                m,q=categorical(top,cases,chrom,draw)
                rates.append(dict(**key,event='new_site',**m))
                if source=='all':
                    for event in EVENTS[1:]:
                        info,_=categorical(top,events[event].to_numpy(dtype=bool),chrom,draw)
                        rates.append(dict(**key,event=event,**info))
                contrast=q-prev
                coverage=m['captured']-prior['captured']
                low,high=np.quantile(contrast,[.025,.975])
                quality.append(dict(**key,n=len(test),Q2=err,low=lower,high=upper,mae=mae,
                     spearman=spearmanr(score,outcome).statistic,peak_auc=auc,auc_low=a,auc_high=bound,
                     top15=m['high_count'],at_cutoff=tied.sum(),accepted_ties=included,
                     min_top15=possible_min,max_top15=possible_max,also_old=(top&earlier&cases).sum(),
                     previous_only=(~top&earlier&cases).sum(),new_only=(top&~earlier&cases).sum(),
                     shared_top=(top&earlier).sum(),share_change=coverage,change_low=low,change_high=high))
                comparisons[name]=(err,b,auc,curve,q,top,squared)
            for left,right in differences():
                assert set(options[left])<set(options[right])
                v,boot,c,a,s,u,e=comparisons[left]
                t1,t2,t3,t4,t5,t6,t7=comparisons[right]
                lp,hp=np.quantile(t2-boot,[.025,.975]);la,ha=np.quantile(t4-a,[.025,.975])
                lq,hq=np.quantile(t5-s,[.025,.975])
                performance.append(dict(training=source,testing=target,target=tag,base=left,extended=right,
                       gain_Q2=t1-v,gain_Q2_low=lp,gain_Q2_high=hp,
                       gain_auc=t3-c,gain_auc_low=la,gain_auc_high=ha,
                       extra_captured=np.sum(t6&cases)-np.sum(u&cases),
                       gain_fraction=(np.sum(t6&cases)-np.sum(u&cases))/cases.sum(),
                       gain_fraction_low=lq,gain_fraction_high=hq,chrom_improved=(t7<e).sum()))
            scores.append(traces)
        print('Tested',source,target,'models',len(options),flush=True)
    t=pd.DataFrame(quality)
    for label,table in [('quality.tsv',t),('prediction.tsv.gz',pd.concat(scores,ignore_index=True)),
             ('contrasts.tsv',pd.DataFrame(performance)),('events.tsv',pd.DataFrame(rates)),
             ('errors.tsv.gz',pd.DataFrame(checks)),('coefficients.tsv.gz',pd.DataFrame(slopes))]:
        write(table,TAB/(prefix+label))
    print(t[t.training.eq('all')][['target','model','Q2','low','high','peak_auc','top15',
                         'also_old','shared_top']].round(4).to_string(index=False))


if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('stage',choices=STAGES)
    main(a.parse_args().stage)
