# investigations/polycomb/code/pair_shares.py
"""Take each real pair's high-side share before averaging the 36 K36me2 assignments."""
import argparse
from collections import defaultdict

import numpy as np
import pandas as pd

from helpers import AUTO,TAB,read,write
from me1_within import inputs,HALVES,OPPOSITE,interaction,delta,design,uncertainty
from side_contribution import fraction_ols,chromosome_draws
from within_influence import assignments
from within_orientation import nominate,features,balanced,BalanceFailure,PerfectSeparationWarning


def plans(stage):
    # With no separate K27me3 baseline use every P12 and adult library.
    yield 'sequence','none',[],False
    core={'ac':['ac'],'me1':['me1'],'both':['ac','me1']}
    if stage=='all':
        core.update(activity=['ac','ub'],combined=['ac','me1','ub'],
                    complete=['ac','me1','ub','normal'])
    for rule,labels in core.items():
        yield rule,'none',labels,True
    rule='complete' if stage=='all' else 'both'
    for half in HALVES:
        for add in [False,True]:
            yield rule,half,core[rule],add


def compact(rows,h,l):
    total=rows[h]+rows[l]
    part=100.*np.divide(rows[h],total,out=np.full_like(total,.5),where=total>0.)
    assert np.all((part>=0.)&(part<=100.))
    return part,total>0


def covariates(d,ctrl,plan,h,l,matrices,meta,stage):
    rule,half,adjust,add=plan
    basis=features(d,ctrl,rule,half,adjust,stage)
    if rule=='sequence':
        return basis
    columns={}
    for key in (['early','adult'] if half!='none' else [])+adjust:
        ids=HALVES[half][:2] if key in ['early','adult'] else np.arange(len(meta[key]))
        y=matrices[key][:,ids]
        for j,idx in enumerate(ids):
            name=meta[key].key.iat[idx]
            columns[name+'_raw']=y[:,j]
            columns[name+'_log']=np.log2(.025+y[:,j])
        if add:
            # Coding groups share neither block nor gene. At a nominated
            # pair the two rows receive complementary shares. Matching
            # their signed difference then forces an average of exactly 50%.
            response,_=compact(y,h,l)
            for j,idx in enumerate(ids):
                u=np.zeros(len(d))
                u[h]=response[:,j]
                u[l]=100.-response[:,j]
                columns[meta[key].key.iat[idx]+'_share']=u
    q=pd.concat([basis,pd.DataFrame(columns)],axis=1)
    assert q.columns.is_unique and np.isfinite(q.to_numpy()).all()
    return q


def match(stage,d,matrices,meta,logs):
    support=[];errors=[];weights=defaultdict(list);upper=[];lower=[];checked=[]
    labels={}
    for ident,h,l,selected,ctrl,test in nominate(d,logs,'internal','k36'):
        assert len(h)==len(l)==1451 and len(np.unique(np.r_[h,l]))==2902
        upper.append(h);lower.append(l)
        checked.append(test[h]-test[l])
        for plan in plans(stage):
            rule,half,markers,add=plan
            code=rule+'_'+half+('_fractions' if add else '_raw')
            tag=dict(setting=code,rule=rule,baseline=half,share_adjustment=add)
            labels[code]=(tag,markers)
            x=covariates(d,ctrl,plan,h,l,matrices,meta,stage)
            try:
                w,diag=balanced(d,h,l,x)
            except (BalanceFailure,PerfectSeparationWarning) as err:
                errors.append(dict(**tag,**ident,reason=str(err)))
                continue
            assert np.allclose(w[h,0],w[l,1])
            v=w[h,0]
            gap=(w[:,0]-w[:,1])@x.to_numpy()
            idx=x.columns.str.endswith('_share')
            if np.any(idx):
                np.testing.assert_allclose(gap[idx],0.,atol=1.e-7,rtol=0)
            support.append(dict(**tag,**ident,**diag,n_covariates=x.shape[1],
                   assigned_gap=v@(selected[h]-selected[l]),validation_gap=v@checked[-1],
                   share_gap=np.max(np.abs(gap[idx]),initial=0.)))
            weights[code].append(v)
        print('assignment',ident['split'],'fits',len(support),'failures',len(errors),flush=True)
    prefix='pair_shares_'+stage+'_'
    write(pd.DataFrame(support),TAB/(prefix+'support.tsv.gz'))
    write(pd.DataFrame(errors) if errors else pd.DataFrame(columns=['setting','split','reason']),TAB/(prefix+'failed.tsv'))
    h=np.array(upper);l=np.array(lower)
    assert h.shape==l.shape==(36,1451)
    u=d.id.to_numpy()[h]
    assert np.all(u==d.id.to_numpy()[l]) and np.all(u==u[0])
    assert np.all(d.internal.to_numpy()[h]) and np.all(d.internal.to_numpy()[l])
    # Assemble each high and low gene assignment once. Columns give all
    # successful matching weights on that single set of nominated pairs.
    pair=pd.DataFrame(dict(gene=u.ravel(),split=np.repeat(np.arange(36),1451),
                           high=d.block.to_numpy()[h.ravel()],low=d.block.to_numpy()[l.ravel()],
                           validated=np.asarray(checked).ravel()))
    old=read(TAB/f'within_adjusted_{stage}_pairs.tsv.gz')
    k=old[old.balance.eq('library')].copy()
    index=pd.MultiIndex.from_arrays([pair.split,pair.gene])
    actual={}
    for key,rows in weights.items():
        if len(rows)!=36:
            print('Incomplete membership',key,len(rows),flush=True)
            continue
        tag,_=labels[key]
        a=np.asarray(rows)
        np.testing.assert_allclose(a.sum(axis=1),1.)
        if tag['baseline']!='none' and not tag['share_adjustment']:
            direct=k[k.baseline==tag['baseline']].set_index(['split','id']).loc[index]
            np.testing.assert_array_equal(direct.high,pair.high)
            np.testing.assert_array_equal(direct.low,pair.low)
            np.testing.assert_allclose(direct.weight,a.ravel(),atol=1.e-8)
        elif tag['rule']=='sequence':
            base=assignments(d)
            for j,idx in enumerate([h,l]):
                ref=np.bincount(idx.ravel(),weights=a.ravel()/36.,minlength=len(d))
                np.testing.assert_allclose(ref,base[:,j],atol=1.e-8)
        pair[key]=a.ravel()
        actual[key]=a/36.
    write(pair,TAB/(prefix+'positions.tsv.gz'))
    return actual,h,l,labels,np.array(checked)


def fitted(v,weights,q,s,draw):
    # v has shape rotation by gene by outcome library, with the same gene
    # order in each rotation. Build one contribution per gene and sample.
    mass=weights.sum(axis=0)
    assert np.isclose(mass.sum(),1.)
    m=mass>0
    values=np.einsum('ug,ugs->gs',weights,v)
    by_gene=np.divide(values,mass[:,None],out=np.zeros_like(values),where=mass[:,None]>0.)
    result=fraction_ols(by_gene,mass,s,draw)
    np.testing.assert_allclose(result[2],values.sum(axis=0),atol=1.e-9)
    return result,by_gene


def difference(current,base,s):
    values=current[2]-base[2]
    fit=design(s)(values)
    half=uncertainty(fit)
    trials=current[1]-base[1]
    lower,upper=np.quantile(trials,[.025,.975])
    np.testing.assert_allclose(fit['estimate'],current[0]['estimate']-base[0]['estimate'],atol=1.e-8)
    return (dict(**fit,low=fit['estimate']-half,high=fit['estimate']+half,chr_low=lower,chr_high=upper),
           trials,values,np.split(values,2))


def events(local,bio,weight,draw,meta):
    rows=[];labels=[]
    for tag in ['early','adult','me1','ac']:
        t=local[tag]
        u=delta(t)
        bio[tag]=u
        v=[]
        for day,ids in meta[tag].groupby('collection').indices.items():
            assert meta[tag].condition.iloc[ids].tolist()==['ctrl']*(len(ids)//2)+['mut']*(len(ids)//2)
            a=delta(t[:,ids])
            bio[tag+'_'+str(day)]=a
            v.append(a)
        c=np.array(v)
        # Each collection contributes its measured number of real samples.
        weights=meta[tag].groupby('collection').size().to_numpy()
        np.testing.assert_allclose(np.average(c,axis=0,weights=weights),u,atol=1.e-10)
        flags={'higher':u>0,'lower':u<0,'same':u==0,'higher_all':(c>0).all(axis=0),
               'lower_all':(c<0).all(axis=0)}
        for key,mask in flags.items():
            labels.append((tag,key,mask))
    a=bio.adult.to_numpy();m=bio.me1.to_numpy();z=bio.ac.to_numpy()
    for i,first in enumerate(['lower','higher']):
        for j,second in enumerate(['lower','higher']):
            for k,third in enumerate(['lower','higher']):
                keep=((a>0) if i else (a<0))&((m>0) if j else (m<0))&((z>0) if k else (z<0))
                labels.append(('adult_me1_ac',first+'_'+second+'_'+third,keep))
    for tag,key,mask in labels:
        interval=draw((mask*weight)[:,None])/draw(weight[:,None])
        rows.append(dict(marker=tag,direction=key,count=int(mask.sum()),n=len(mask),proportion=mask.mean(),
                        weighted=weight@mask,chr_low=np.quantile(interval,.025),chr_high=np.quantile(interval,.975)))
    return pd.DataFrame(rows),bio


def run(stage):
    d,raw,s,logs,_=inputs('map30',stage)
    d['first']=d.ordinal.eq(1);d['last']=d.ordinal.eq(d.n_full)
    y={key:value for key,value in raw.items() if key!='k36'}
    w,h,l,info,validation=match(stage,d,y,s,logs)
    q=d.iloc[h[0]][['id','name','chrom']].reset_index(drop=True)
    assert q.id.is_unique and set(q.chrom)==set(AUTO)
    draw=chromosome_draws(q.chrom.to_numpy())
    observed={key:compact(values,h,l) for key,values in y.items()}
    has_signal=observed['early'][1].all(axis=2)&observed['adult'][1].all(axis=2)
    local={};rows=[];library=[];forced=[];reference={}
    for key,weights in w.items():
        stamp,markers=info[key]
        baseline=stamp['baseline'];phase=stamp['share_adjustment']
        for zero in ['half','observed']:
            adjusted=weights.copy()
            if zero=='observed':
                # A sensitivity using the same nonzero pairs at both
                # ages. This can disturb balance on the included markers.
                adjusted*=has_signal
                adjusted/=adjusted.sum(axis=1)[:,None]*len(adjusted)
            np.testing.assert_allclose(adjusted.sum(axis=1),1./36.)
            mass=adjusted.sum(axis=0)
            context=dict(**stamp,zero=zero,pairs=int((adjusted>0).sum()),genes=int((mass>0).sum()),
                         effective=1./(mass@mass),validated=(validation*adjusted).sum())
            fits={};samples={}
            for name,(values,seen) in observed.items():
                index=np.arange(values.shape[-1])
                if name in ['early','adult'] and baseline!='none':
                    index=HALVES[OPPOSITE[baseline]]
                selected=s[name].iloc[index].reset_index(drop=True)
                if phase and zero=='half' and (name in markers or (name in ['early','adult'] and baseline!='none')):
                    test=HALVES[baseline][:2] if name in ['early','adult'] else index
                    moment=np.einsum('ug,ugs->s',adjusted,values[:,:,test])
                    np.testing.assert_allclose(moment,50.,atol=1.e-7)
                    forced.append(pd.DataFrame(dict(key=s[name].key.iloc[test].to_numpy(),average=moment,
                                  marker=name,setting=key)))
                if name not in ['early','adult'] and (name in markers or zero=='observed'):
                    continue
                stat,g=fitted(values[:,:,index],adjusted,q,selected,draw)
                if key=='sequence_none_raw' and zero=='half':
                    local[name]=g
                if name not in ['early','adult']:
                    rows.append(dict(**context,comparison='position',outcome=name,**stat[0]))
                else:
                    fits[name]=stat;samples[name]=selected
                library.append(pd.DataFrame(dict(sample=selected.key,collection=selected.collection,sex=selected.sex,
                       condition=selected.condition,share=stat[2])).assign(**context,outcome=name))
            for comparison in ['position','minus_sequence']:
                if key=='sequence_none_raw' and comparison!='position':
                    continue
                response=fits
                if comparison=='minus_sequence':
                    base=reference[zero]
                    if baseline!='none':
                        base={}
                        for name in ['early','adult']:
                            v=observed[name][0][:,:,HALVES[OPPOSITE[baseline]]]
                            wt=w['sequence_none_raw'].copy()
                            if zero=='observed':
                                wt*=has_signal
                                wt/=wt.sum(axis=1)[:,None]*len(wt)
                            base[name]=fitted(v,wt,q,samples[name],draw)[0]
                    response={name:difference(fits[name],base[name],samples[name]) for name in ['early','adult']}
                elif key=='sequence_none_raw':
                    reference[zero]=fits
                for age in ['early','adult']:
                    rows.append(dict(**context,comparison=comparison,outcome=age,**response[age][0]))
                rows.append(dict(**context,comparison=comparison,outcome='adult_minus_early',
                                  **interaction(response['early'],response['adult'])))
    mass=w['sequence_none_raw'].sum(axis=0)
    freq,genes=events(local,q.copy().assign(weight=mass),mass,draw,s)
    prefix='pair_shares_'+stage+'_'
    t=pd.DataFrame(rows)
    for name,table in [('effects.tsv',t),('library.tsv.gz',pd.concat(library,ignore_index=True)),
         ('constraints.tsv.gz',pd.concat(forced,ignore_index=True)),('frequencies.tsv',freq),('genes.tsv.gz',genes)]:
        write(table,TAB/(prefix+name))
    print('Sites with denominator in all 16 H3K27me3 samples in every rotation',has_signal.all(axis=0).sum())
    print(t[(t.comparison=='position')&(t.zero=='half')&(t.outcome=='adult')][
         ['setting','genes','effective','validated','estimate','low','high','chr_low','chr_high']].round(4).to_string(index=False))
    print(freq[freq.marker=='adult_me1_ac'].round(4).to_string(index=False))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('stage',choices=['initial','all'])
    run(p.parse_args().stage)
