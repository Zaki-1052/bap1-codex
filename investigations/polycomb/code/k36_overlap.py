# investigations/polycomb/code/k36_overlap.py
"""Distinguish spatial co-enrichment from the correlation of genotype effects.

Compare K36me2 and K27me3 within each age, genotype, and previously selected
interval set. The 4 kb reference marks are independent of Bap1. They also
define the contexts in a four-group check on the original active sites.
"""
from collections import defaultdict

import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr

from coding_joint import interval
from cross_design import NoSupport,balance
from cross_groups import arms
from events import compare
from helpers import AUTO,TAB,read,write
from k36_six import pairs
from me1_forecast import signals
from me1_within import inputs,delta
from methyl_groups import preparation,tag
from methyl_readouts import ARM,data,readout
from propensity import normal_windows
from side_evidence import chromosome_draws
from substrate import frequencies

NORMAL_MARKS=['H3K36me2','H3K27me3']
GROUPS=['rest_lowerK','rest_higherK','above_lowerK','above_higherK']
COMPARISONS={
    'K_at_lowM':'K_in_rest','K_at_highM':'K_in_above',
    'M_at_lowK':'above_in_lowerK','M_at_highK':'above_in_higherK',
    'difference_of_differences':'K_in_above_minus_rest',
    'lowM_highK_minus_highM_lowK':'rest_higherK_minus_above_lowerK',
    'high_both_minus_low_both':'above_higherK_minus_rest_lowerK',
    'K_average':'K_average','M_average':'above_average',
    **dict(zip(ARM,GROUPS,strict=True))}
SHARED=['ub_c','ub_d','ac_c','ac_d','n_ub_c','n_ub_d','n_ac_c','n_ac_d',
        'atac_c','protein_body','cgi','gc','lnref','lntss','hidden',
        'initial_rna','window_ctrl','baseline']
PUBLIC=['P21_k36','P21_k27','P21_k36_sq','P21_k27_sq']
DOSE=['score','score_squared']
EVENTS=['gain','loss','new_site','above','below','untested','uncertain','large_gain']


def profiles(d,k):
    t=read(TAB/'laas_all_regions.tsv.gz')
    centers=t[t.landmark.str.startswith('ub_')].set_index('landmark',verify_integrity=True).loc[d.landmark].reset_index()
    quiet=t[t.quiet].reset_index(drop=True)
    assert len(quiet)==1477 and quiet.landmark.is_unique and centers.landmark.equals(d.landmark)
    assert len(centers)==4752 and len(d)==4752
    normal=normal_windows(d)
    np.testing.assert_allclose(centers[normal.columns],normal)
    for group,z in [('quiet',quiet),('rounded',centers)]:
        assert (z.end-z.start==4000).all() and set(z.chrom)==set(AUTO)
        key=z[['landmark','chrom','start','end']].copy()
        for age in ['P7','P21']:
            for mark in NORMAL_MARKS:
                raw=z[age+'_'+mark+'_IP'].to_numpy()
                inp=z[age+'_'+mark+'_input'].to_numpy()
                adjusted=z[age+'_'+mark+'_adj'].to_numpy()
                np.testing.assert_allclose(adjusted,np.log2((raw+.25)/(inp+.25)),atol=1.e-9)
        for measure in ['IP','adj']:
            r=[]
            for age in ['P7','P21']:
                value=z[[age+'_'+name+'_'+measure for name in NORMAL_MARKS]].to_numpy()
                yield group,measure,age,key,value
                r.append((rankdata(value,axis=0)-.5)/len(z))
            yield group,measure,'P21_minus_P7_rank',key,r[1]-r[0]
        for state in ['ctrl','mut']:
            value=z[[state+'_'+m+'_CUT' for m in NORMAL_MARKS]].to_numpy()
            if state=='ctrl':
                first=value.copy()
            yield group,'plot_mean',state,key,value
        yield group,'plot_mean','mut_minus_ctrl',key,np.log2(value+1)-np.log2(first+1)
    sample,_,rate=signals(d,'adult','map30')
    assert sample.condition.to_list()==['ctrl']*4+['mut']*4
    key=d[['landmark','chrom','center']].assign(start=d.center-2000,end=d.center+2001)
    y=np.log2(rate+.25).reshape(len(d),2,4)
    q=np.stack([k.mean(axis=2),y.mean(axis=2)],axis=2)
    for label,v in [('ctrl',q[:,0]),('mut',q[:,1]),('mut_minus_ctrl',q[:,1]-q[:,0])]:
        yield 'exact','six_pairs',label,key,v
    b,raw,_,_,_=inputs('map30','initial')
    use=(b.expressed&b.internal&b.groupby('id').internal.transform('sum').ge(2)).to_numpy()
    key=b.loc[use,['id','block','chrom','start','end','bp']].copy().reset_index(drop=True)
    assert len(key)==11509 and key.id.nunique()==1451
    t=[]
    for assay,offset in [('k36',1.),('adult',.025)]:
        z=np.log2(raw[assay][use]+offset)
        h=np.column_stack([a.mean(axis=1) for a in np.split(z,2,axis=1)])
        np.testing.assert_allclose(h[:,1]-h[:,0],delta(z),atol=1.e-10)
        x=pd.DataFrame(h)
        t.append((x-x.groupby(key.id).transform('mean')).to_numpy())
    v=np.stack(t,axis=2)
    for label,x in [('ctrl',v[:,0]),('mut',v[:,1]),('mut_minus_ctrl',v[:,1]-v[:,0])]:
        yield 'gene_interior','six_pairs_centered',label,key,x


def joint(group,measure,age,key,matrix):
    assert matrix.shape==(len(key),2) and np.isfinite(matrix).all()
    a,b=matrix.T
    r=spearmanr(a,b).statistic
    p=key.chrom.to_numpy()
    omissions=[]
    for c in AUTO:
        q=p!=c
        omissions.append(spearmanr(a[q],b[q]).statistic)
    lo,hi=interval(r,np.asarray(omissions))
    upper=a>=np.quantile(a,.75)
    event=b>=np.quantile(b,.75)
    stamp=dict(population=group,measurement=measure,age=age,n=len(a))
    f=dict(**stamp,**compare(key,upper,event,'top_quarter_k27',group))
    assert f['n_case']==upper.sum() and f['events_case']==(upper&event).sum()
    f.update(rho=r,rho_low=lo,rho_high=hi,top_k36=upper.sum(),top_k27=event.sum(),
             overlap=(upper&event).sum(),expected=upper.mean()*event.sum())
    if 'id' in key:
        size=key.groupby('id').id.transform('size')
        a1,b1=rankdata(matrix,axis=0).T
        h=np.cov(a1,b1,aweights=1./size)
        f['rho_equal_gene_weight']=h[0,1]/np.sqrt(h[0,0]*h[1,1])
    return f,key.assign(k36=a,k27=b,top36=upper,top27=event,**stamp)


def settings(d):
    ref=read(TAB/'laas_all_regions.tsv.gz')
    t=ref[ref.landmark.str.startswith('ub_')].set_index('landmark').loc[d.landmark]
    for method in ['adj','IP']:
        x=t[['P21_'+a+'_'+method for a in NORMAL_MARKS]].to_numpy()
        ranks=(rankdata(x,axis=0)-.5)/len(x)
        status=x>np.median(x,axis=0)
        for names,flag in [('joint',status.all(axis=1)),('k36',status[:,0]),('k27',status[:,1])]:
            if names!='joint' and method!='adj':
                continue
            z=d.copy()
            z['positive']=flag
            for j,key in enumerate(PUBLIC[:2]):
                z[key]=ranks[:,j]
                z[key+'_sq']=ranks[:,j]**2
            yield method+'_'+names,z


def assign(d,k):
    active={}
    support=[];fail=[];means=[];illustrations=[];history=[]
    for name,x in settings(d):
        batches=defaultdict(list)
        for step,(nom,baseline,check) in enumerate(pairs('balanced')):
            idx,z,g,a,b=arms(x,k,nom,baseline,check)
            assert len(z)==len(idx) and np.all((g>=2)==x.positive.to_numpy()[idx])
            assert set(nom)|set(baseline)|set(check)==set(range(6))
            if step==0:
                illustrations.append(z[['landmark','chrom','score','baseline','validation',*PUBLIC[:2]]].assign(
                   assignment=np.asarray(GROUPS)[g],definition=name))
            for rule in ['raw','matched']:
                label=dict(definition=name,method=rule)
                info=dict(**label,split=step,assigned=tag(nom),baseline_ids=tag(baseline),
                          checked=tag(check),p25=a,p75=b)
                try:
                    specs=(SHARED,PUBLIC,DOSE) if rule=='matched' else ()
                    fit=balance(z,g,*specs,min_ess=40.)
                except NoSupport as why:
                    fail.append(dict(**info,reason=str(why)))
                    continue
                if rule=='matched':
                    for fields,tests in [(SHARED,[(0,1),(0,2),(0,3)]),
                                         (PUBLIC,[(0,1),(2,3)]),(DOSE,[(0,2),(1,3)])]:
                        actual=fit.weights.T@z[fields].to_numpy(dtype=float)
                        for i,j in tests:
                            np.testing.assert_allclose(actual[i],actual[j],atol=1.e-7)
                full=np.zeros((len(x),4))
                full[idx]=fit.weights
                batches[rule].append(full)
                support.append(dict(**info,**fit.status))
                values=[*SHARED,*PUBLIC,*DOSE,'validation']
                avg=fit.weights.T@z[values].to_numpy(dtype=float)
                for i,arm in enumerate(GROUPS):
                    w=fit.weights[:,i]
                    means.append(dict(**info,group=arm,raw_n=int((g==i).sum()),ess=1./(w@w),
                                   **dict(zip(values,avg[i],strict=True))))
                history.append(dict(**info,rest=avg[1,-1]-avg[0,-1],above=avg[3,-1]-avg[2,-1],
                   gap=avg[3,-1]-avg[2,-1]-avg[1,-1]+avg[0,-1]))
        for rule,parts in batches.items():
            if len(parts)==36:
                w=np.mean(parts,axis=0)
                np.testing.assert_allclose(w.sum(axis=0),1.)
                active[name,rule]=w
            print('Completed',name,rule,len(parts),'of 36',flush=True)
    assert len(support)+len(fail)==36*4*2
    write(pd.DataFrame(support),TAB/'k36_overlap_support.tsv')
    write(pd.DataFrame(means),TAB/'k36_overlap_groups.tsv.gz')
    write(pd.DataFrame(history),TAB/'k36_overlap_held.tsv')
    write(pd.concat(illustrations,ignore_index=True),TAB/'k36_overlap_first.tsv.gz')
    write(pd.DataFrame(fail) if fail else pd.DataFrame(columns=['definition','method','split','reason']),
          TAB/'k36_overlap_unsupported.tsv')
    return active


def analysis(d,active):
    source=list(data(d))
    seen=read(TAB/'raw_adult_site_map30.tsv.gz').set_index('landmark').loc[d.landmark].reset_index()
    assert seen.landmark.equals(d.landmark) and seen.new_site.sum()==54
    fn=chromosome_draws(d.chrom.to_numpy())
    results=[];lib=[];weight=[];rates=[]
    for (profile,method),w in active.items():
        tag0=dict(definition=profile,method=method)
        weight.append(pd.DataFrame(w,columns=GROUPS).assign(**tag0,landmark=d.landmark))
        effects,libraries=readout(d,w,source,tag0,fn)
        for row in effects:
            row['contrast']=COMPARISONS[row['contrast']]
        values=pd.concat(libraries,ignore_index=True)
        values['contrast']=values.contrast.map(COMPARISONS)
        assert set(values.contrast)==set(GROUPS)
        results.extend(effects);lib.append(values)
        for status,j in [('rest',0),('above',2)]:
            pair=w[:,[j+1,j]]
            for event in EVENTS:
                f,_=frequencies(d,pair,seen[event].to_numpy(dtype=float),dict(**tag0,group=status,event=event),fn)
                rates.append(f)
    r=pd.DataFrame(results)
    write(r,TAB/'k36_overlap_effects.tsv')
    write(pd.concat(lib,ignore_index=True),TAB/'k36_overlap_libraries.tsv.gz')
    write(pd.concat(weight,ignore_index=True),TAB/'k36_overlap_weights.tsv.gz')
    write(pd.DataFrame(rates),TAB/'k36_overlap_events.tsv')
    print(r[(r['mode']=='map30')&(r.outcome=='adult')&r.contrast.str.startswith('K_in_')][
          ['definition','method','scale','contrast','estimate','low','high','chr_low','chr_high']].round(4).to_string(index=False))


def run():
    d,_,k=preparation()
    summary=[];locations=[]
    for group,measure,age,key,matrix in profiles(d,k):
        stats,frame=joint(group,measure,age,key,matrix)
        summary.append(stats);locations.append(frame)
    t=pd.DataFrame(summary)
    write(t,TAB/'k36_overlap_levels.tsv')
    write(pd.concat(locations,ignore_index=True),TAB/'k36_overlap_coordinates.tsv.gz')
    print(t[['population','measurement','age','n','rho','rho_low','rho_high','top_k36',
             'top_k27','overlap','expected']].round(3).to_string(index=False),flush=True)
    active=assign(d,k)
    analysis(d,active)


if __name__=='__main__':
    run()
