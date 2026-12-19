# investigations/polycomb/code/normal_matched.py
"""Does a normal H3K27me1 age difference matter among sites with similar mature levels?"""
from itertools import product
import warnings

import numpy as np
import pandas as pd
from scipy.stats import t

from branches import weigh,BalanceFailure,PerfectSeparationWarning
from gene_timing import RGENE,designs
from helpers import TAB,read,write
from me1_within import HALVES,OPPOSITE,interaction
from methyl_age import age_fit
from normal_course import sources,table
from side_evidence import chromosome_draws,population_contrast
from substrate import frequencies
from within_mask import summarize

RULES=['raw','genomic','normal','P63','P78','normal_P63','normal_P78']
GROUPS={'P63':'A','P78':'B'}
ASSAYS=['me1','early','adult']


def baseline_columns(d,mode):
    if mode=='long':
        q=d[['GC','CG','hidden','unresolved','fraction']].astype(float).copy()
        q['length']=np.log(d.gene_bp)
        q['retained']=np.log(d.retained_bp)
    else:
        assert mode=='sites'
        q=d[['gc','lnref','hidden','lntss','protein_body','cgi']].astype(float).copy()
    for key in list(q.columns):
        if q[key].nunique()>2:
            q[key+'_square']=q[key]**2
    return q


def construct(q,x,rule,late):
    if rule=='raw':
        return q[[]]
    v=q.copy()
    if rule.startswith('normal'):
        z=x['normal'][:,late+2]
        v['normal_mature']=z
        v['normal_mature_sq']=z**2
    group=rule.split('_')[-1]
    if group in GROUPS:
        z=x['me1'][:,HALVES[GROUPS[group]][:2]]
        for i in [0,1]:
            v[f'control_{i}']=z[:,i]
            v[f'control_sq_{i}']=z[:,i]**2
        v['control_mean_square']=z.mean(axis=1)**2
    assert np.isfinite(v.to_numpy()).all()
    return v


def weight(d,x,population,scale):
    common=baseline_columns(d,population)
    results=[];omitted=[];kept={key:[] for key in RULES}
    observed=x['normal']
    for early,late in product([0,1],repeat=2):
        first=observed[:,early];last=observed[:,2+late]
        exposure=last-first
        a,b=np.quantile(exposure,[.25,.75])
        assert b>a
        high=exposure>=b
        low=exposure<=a
        use=high|low
        other_first=observed[:,1-early]
        other_last=observed[:,2+1-late]
        for rule in RULES:
            tag=dict(population=population,scale=scale,rule=rule,P12=early+1,P94=late+1,
                     n_high=high.sum(),n_low=low.sum(),lower=a,upper=b)
            v=construct(common,x,rule,1-late)
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter('error',PerfectSeparationWarning)
                    h,l,audit=weigh(high[use],v[use].reset_index(drop=True))
                if min(1./(h@h),1./(l@l))<20. or max(h.max(),l.max())>.15:
                    raise BalanceFailure('Effective group size below 20 or weight >0.15')
            except (BalanceFailure,PerfectSeparationWarning) as err:
                omitted.append(dict(**tag,why=str(err)))
                continue
            w=np.zeros((len(d),2));w[use]=np.column_stack([h,l])
            sign=w[:,0]-w[:,1]
            attrs=dict(selected=sign@exposure,unused_P12=sign@other_first,
                 other_P94=sign@other_last,other_age=sign@(other_last-other_first),
                 control_P63=sign@x['me1'][:,:2].mean(axis=1),control_P78=sign@x['me1'][:,2:4].mean(axis=1),
                 high_ess=1./(h@h),low_ess=1./(l@l),max_weight=w.max(),features=v.shape[1],
                 max_smd=0. if not len(audit) else audit.weighted_smd.abs().max())
            if rule.startswith('normal'):
                assert abs(attrs['other_P94'])<1.e-6
            if rule.split('_')[-1] in GROUPS:
                assert abs(attrs['control_'+rule.split('_')[-1]])<1.e-6
            results.append(dict(**tag,**attrs))
            kept[rule].append(w)
    assert len(results)+len(omitted)==4*len(RULES)
    combined={}
    for rule,weights in kept.items():
        if len(weights)!=4:
            print('Incomplete four-way support',population,scale,rule,len(weights),flush=True)
            continue
        combined[rule]=np.mean(weights,axis=0)
    return combined,results,omitted


def evaluate(d,x,s,w,rule,draw):
    high,low=w.T
    name=rule.split('_')[-1]
    positions=HALVES[OPPOSITE[GROUPS[name]]] if name in GROUPS else np.arange(8)
    library_indices={'me1':positions,'early':np.arange(8),'adult':np.arange(8)}
    values={}
    for label in ASSAYS:
        idx=library_indices[label]
        z=x[label][:,idx]
        y,b=population_contrast(z,high,low,draw,'difference')
        sample=s[label].iloc[idx].reset_index(drop=True)
        values[label]=(y,b,sample)
    return values


def estimate(tag,profile,base=None):
    report=[];lib=[];fit={}
    for label,(v,b,meta) in profile.items():
        if base is not None:
            a,u,s=base[label]
            assert s.key.equals(meta.key)
            v=v-a;b=b-u
        test=summarize(v,b,meta)
        fit[label]=test
        report.append(dict(**tag,outcome=label,**test[0]))
        lib.append(pd.DataFrame(dict(sample=meta.key,collection=meta.collection,sex=meta.sex,
                     condition=meta.condition,contrast=v)).assign(**tag,outcome=label))
    report.append(dict(**tag,outcome='adult_minus_early',**interaction(fit['early'],fit['adult'])))
    return report,lib


def rna(d):
    q=read(RGENE/'public_rnaseq_biology.tsv')
    v=read(RGENE/'salmon_joint_unadjusted_normalized_counts.tsv').set_index('gene_id')
    assert d.id10.is_unique and len(q)==24 and set(v.columns)==set(q.accession)
    data=np.log2(v.loc[d.id10,q.accession].to_numpy(dtype=float)+.5)
    assert np.isfinite(data).all()
    z=np.linalg.pinv(designs(q))@data.T
    return q,data,np.column_stack([z[-2],z[-2]+z[-1],z[-1]])


def evaluate_rna(d,data,w,draw,tag):
    samples,values,coef=data
    raw=d[['early_lfc','adult_lfc','interaction_lfc']].to_numpy()
    assert np.isfinite(raw).all()
    delta=w[:,0]-w[:,1]
    profile=delta@values
    matched=age_fit(samples,profile)
    expected=delta@coef
    historical=delta@raw
    mass=draw(w)
    reps=draw(coef*w[:,0,None])/mass[:,0,None]-draw(coef*w[:,1,None])/mass[:,1,None]
    out=[]
    for j,k in enumerate(['early','adult','adult_minus_early']):
        e,var,df=matched[j]
        np.testing.assert_allclose(e,expected[j],atol=1.e-8)
        half=t.ppf(.975,df)*np.sqrt(var)
        lower,upper=np.quantile(reps[:,j],[.025,.975])
        out.append(dict(**tag,age=k,estimate=e,low=e-half,high=e+half,
              chr_low=lower,chr_high=upper,adjusted_deseq=historical[j]))
    sample=samples[['public_name','condition','stage','age_days','sex','birth_date','collection_date']]
    return out,sample.assign(**tag,contrast=profile)


def calls(d,group):
    if group=='long':
        q=d[['id','chrom','name','gene_bp','me1','q_me1','adult','q_adult','adult_lfc','adult_q']].copy()
        q['center']=d.center
        q['landmark']=d.id
        q['hidden']=d.hidden
        for label,fc,p in [('me1','me1','q_me1'),('me3','adult','q_adult'),('RNA','adult_lfc','adult_q')]:
            q[label+'_increase']=q[fc].gt(0)&q[p].lt(.05)
            q[label+'_decrease']=q[fc].lt(0)&q[p].lt(.05)
            q[label+'_positive']=q[fc].gt(0)
            q[label+'_negative']=q[fc].lt(0)
    else:
        pos=read(TAB/'raw_adult_site_map30.tsv.gz').set_index('landmark').loc[d.landmark].reset_index()
        q=d[['landmark','chrom','center','hidden']].copy()
        for key in ['gain','loss','above','below','new_site','uncertain','untested']:
            q[key]=pos[key]
    return q


def run():
    rates=[];effects=[];samples=[];support=[];failures=[];tables=[];rna_effect=[];rna_samples=[]
    for group,kind in [('long','genes'),('sites','sites')]:
        source=sources(kind)
        for method in ['density','half','rank']:
            d,w,x,s=table(group,method,source)
            draw=chromosome_draws(d.chrom.to_numpy())
            events=calls(d,group)
            r=rna(d) if group=='long' else None
            masses,check,failed=weight(d,x,group,method)
            support.extend(check);failures.extend(failed)
            for rule,a in masses.items():
                matched=rule.split('_')[-1]
                tag=dict(population=group,scale=method,rule=rule,
                         held_me1='both' if matched not in GROUPS else ('P78' if matched=='P63' else 'P63'))
                q=events.copy()
                q['upper']=a[:,0]
                q['lower']=a[:,1]
                tables.append(q.assign(**tag))
                stats=evaluate(d,x,s,a,rule,draw)
                for comparison in ['original','minus_unadjusted']:
                    if rule=='raw' and comparison!='original':
                        continue
                    base=None if comparison=='original' else evaluate(d,x,s,masses['raw'],rule,draw)
                    v,l=estimate(dict(**tag,comparison=comparison),stats,base)
                    effects.extend(v);samples.extend(l)
                if group=='long':
                    terms,levels=evaluate_rna(d,r,a,draw,tag)
                    rna_effect.extend(terms);rna_samples.append(levels)
                for name in events:
                    if not pd.api.types.is_bool_dtype(events[name]):
                        continue
                    item,_=frequencies(events,a,events[name].to_numpy(dtype=float),dict(**tag,event=name),draw)
                    rates.append(item)
            print(group,method,'supported',list(masses),'failed',len(failed),flush=True)
    table0=pd.DataFrame(effects)
    omissions=pd.DataFrame(failures) if failures else pd.DataFrame(columns=['population','scale','rule','why'])
    for label,out in [('effects.tsv',table0),('samples.tsv.gz',pd.concat(samples,ignore_index=True)),
      ('support.tsv',pd.DataFrame(support)),('unsupported.tsv',omissions),('events.tsv',pd.DataFrame(rates)),
      ('weights.tsv.gz',pd.concat(tables,ignore_index=True)),('rna.tsv',pd.DataFrame(rna_effect)),
      ('rna_libraries.tsv.gz',pd.concat(rna_samples,ignore_index=True))]:
        write(out,TAB/('normal_matched_'+label))
    subset=table0[(table0.comparison=='original')&(table0.scale=='density')]
    print(subset.pivot(index=['population','rule'],columns='outcome',values='estimate').round(4).to_string())


if __name__=='__main__':
    run()
