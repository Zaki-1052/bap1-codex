# investigations/polycomb/code/residue_states.py
"""Compare locations with lower H3K27me1 and H3K36me3 but opposite H3K36me2 changes.

The H3K36 assays share animal labels. For each comparison, disjoint
male and female indices nominate the K36me2 direction and K36me3
loss, with the last indices checking both signals. This cannot measure
the missing H3K27me2 state.
"""
import argparse
from itertools import product
import warnings

import numpy as np
import pandas as pd

from branches import weigh,BalanceFailure,PerfectSeparationWarning
from helpers import TAB,read,write
from k36_six import pairs
from k36split import k36matrix
from me1_forecast import signals
from me1_within import interaction
from methyl_groups import preparation,tag
from methyl_readouts import data
from methyl_tri import corrected,crosswalk
from side_evidence import chromosome_draws
from substrate import responses,frequencies
from within_mask import summarize

LIMITS={'sign':(0.,0.),'nominal':(.25,.1),'twice':(.5,.2)}
ARMS=['higher','lower']
BASE=['ub_c','ub_d','ac_c','ac_d','atac_c','protein_body','cgi','gc','lnref','lntss',
      'hidden','window_ctrl','initial_rna']
OUTCOMES=['gain','loss','large_gain','new_site','above','below','uncertain','untested','negative','positive','no_call']


def changes(x,ids):
    return (x[:,1,ids]-x[:,0,ids]).mean(axis=1)


def profile(x,cut_m,cut_k,check=False):
    pre='held_' if check else 'use_'
    mask=(x[pre+'me1']< -cut_m)&(x[pre+'tri']< -cut_k)
    h=mask&(x[pre+'k']>cut_k)
    l=mask&(x[pre+'k']< -cut_k)
    assert not (h&l).any()
    return h.to_numpy(),l.to_numpy()


def assignments(d,m,k,t,modified,phase):
    base=d[BASE].astype('f8').copy()
    if phase=='ub':
        for source in ['ub','ac']:
            s,n,v=signals(d,source,'map30')
            z=np.log2(.25+v)
            a,b=np.split(z,2,axis=1)
            base[source+'_control_raw']=a.mean(axis=1)
            base[source+'_response_raw']=(b-a).mean(axis=1)
    variables=list(base)+['other_k','use_me1','use_tri']
    for run,(i,j) in enumerate(product([0,1],[2,3])):
        first=np.array([i,j])
        second=np.setdiff1d(np.arange(4),first)
        for number,(di,tri,hold) in enumerate(pairs('balanced')):
            assert len(set(np.r_[di,tri,hold]))==6
            q=base.copy()
            q['use_me1']=changes(m,first)
            q['held_me1']=changes(m,second)
            q['use_k']=changes(k,di)
            q['use_tri']=changes(t,tri)
            q['other_k']=k[:,0,tri].mean(axis=1)
            q['held_k']=changes(k,hold)
            q['held_tri']=changes(t,hold)
            for label,v in modified.items():
                q['held_'+label]=changes(v,hold)
            selected=dict(split=run,rotation=number,me1=tag(first),me1_hold=tag(second),
               di=tag(di),tri=tag(tri),k36_hold=tag(hold))
            if run==number==0:
                assert (selected['me1'],selected['di'],selected['tri'],selected['k36_hold'])==('1,3','1,4','2,5','3,6')
            assert np.isfinite(q.to_numpy()).all()
            yield selected,q,variables


def overlap(d,h,l,variables):
    if min(h.sum(),l.sum())<20:
        raise BalanceFailure('Fewer than 20 observations in at least one group')
    keep=h|l
    with warnings.catch_warnings():
        warnings.simplefilter('error',PerfectSeparationWarning)
        w,r,b=weigh(h[keep],d.loc[keep,variables].reset_index(drop=True))
    out=np.zeros((len(d),2));out[keep]=np.column_stack([w,r])
    ess=(out**2).sum(axis=0)**-1
    if min(ess)<20. or out.max()>.15:
        raise BalanceFailure(f'Concentrated weights, minimum effective size {min(ess):.3f}, maximum {out.max():.4f}')
    return out,b.weighted_smd.abs().max()


def group_summary(x,stamp,w,d,arm_masks,strict,sign,variables):
    stats=w.T@x.to_numpy()
    rows=[]
    for i,arm in enumerate(ARMS):
        ii=arm_masks[i]
        assert np.isclose(w[:,i].sum(),1.) and w[~ii,i].sum()==0.
        trial=dict(**stamp,arm=arm,n=int(ii.sum()),n_held=int((strict[i]&ii).sum()),
               n_held_sign=int((sign[i]&ii).sum()),min_genic=int(d.in_760[ii].sum()),
               held_weighted=w[:,i]@strict[i],held_sign_weighted=w[:,i]@sign[i],
               effective=1./(w[:,i]@w[:,i]),max_weight=w[:,i].max())
        rows.append(dict(**trial,**dict(zip(x.columns,stats[i],strict=True))))
    if stamp['method']=='adjusted':
        np.testing.assert_allclose(w[:,0]@x[variables],w[:,1]@x[variables],atol=1.e-7)
    return rows


def measured(w,panel,draw,stamp):
    compare=responses(w,panel,draw)
    effects=[];libraries=[];age={}
    for (marker,scale),(contrast,boot,samples) in compare.items():
        fit=summarize(contrast,boot,samples)
        effects.append(dict(**stamp,outcome=marker,scale=scale,**fit[0]))
        if marker in ['early','adult']:
            age[marker,scale]=fit
        src=[y for name,mode,stat,y,m in panel if mode!='unique' and name==marker and scale==stat]
        assert len(src)==1
        value=w.T@src[0]
        if scale=='ratio':
            value=np.log2(value)
        np.testing.assert_allclose(value[0]-value[1],contrast,atol=1.e-9)
        libraries.append(pd.DataFrame(dict(sample=samples.key,condition=samples.condition,collection=samples.collection,
               sex=samples.sex,higher=value[0],lower=value[1],contrast=contrast)).assign(**stamp,outcome=marker,scale=scale))
    for scale in ['ratio','meanlog']:
        diff=interaction(age['early',scale],age['adult',scale])
        effects.append(dict(**stamp,outcome='adult_minus_early',scale=scale,**diff))
    return effects,libraries


def run(phase):
    d,m,k=preparation()
    t=k36matrix(d,'k36me3')
    assert k.shape==t.shape
    modified,check=corrected(d,t,crosswalk())
    raw=read(TAB/'raw_adult_site_map30.tsv.gz').set_index('landmark').loc[d.landmark].reset_index()
    assert raw.primary.all()
    np.testing.assert_array_equal(d.center,raw.center)
    np.testing.assert_array_equal(d.relative_new,raw.new_site)
    raw['no_call']=~(raw.gain|raw.loss|raw.untested)
    raw['positive']=raw.logFC.gt(0)
    raw['negative']=raw.logFC.lt(0)
    assert raw[['gain','loss','untested','no_call']].sum(axis=1).eq(1).all()
    assert raw[['below','above','untested','uncertain']].sum(axis=1).eq(1).all()
    ann=read(TAB/'methyl_keys_main.tsv')
    assert ann.landmark.equals(d.landmark) and ann.in_760.sum()==760
    x=ann[['landmark','chrom','center','start','end','in_760','gene','id10']].copy()
    x['hidden']=d.hidden
    x=pd.concat([x,raw[[*OUTCOMES,'logFC','FDR','level','endpoint_fdr','ctrl_total','mut_total']]],axis=1)
    g=read(TAB/'methyl_disjoint_genes.tsv').set_index('landmark')
    for field in ['log2_adult_genotype','log2_early_genotype']:
        x[field]=g[field].reindex(x.landmark).to_numpy()
        assert x[field].notna().equals(x.in_760.eq(1))
    x['broad_rna']=d.held_rna
    x['all_me1']=changes(m,np.arange(4))
    x['all_tri']=changes(t,np.arange(6))
    x['all_k']=changes(k,np.arange(6))
    bins=[];fail=[];first=[];support=[];illustration=None
    accum={(cut,kind):[] for cut in LIMITS for kind in ['raw','adjusted']}
    for label in ARMS:
        x['assigned_'+label]=0
        x['verified_'+label]=0
        x['verified_direction_'+label]=0
    for ident,q,fields in assignments(d,m,k,t,modified,phase):
        is_first=ident['split']==ident['rotation']==0
        signs=profile(q,0.,0.,check=True)
        if is_first:
            for col in q.columns:
                x[col]=q[col]
            illustration=x[['landmark','chrom','center','gene','in_760',*q.columns,*OUTCOMES]].copy()
        for cut,(cm,ck) in LIMITS.items():
            high,low=profile(q,cm,ck)
            strict=profile(q,cm,ck,check=True)
            if cut=='nominal':
                for j,hit in enumerate([high,low]):
                    x['assigned_'+ARMS[j]]+=hit.astype(int)
                    x['verified_'+ARMS[j]]+=(hit&strict[j]).astype(int)
                    x['verified_direction_'+ARMS[j]]+=(hit&signs[j]).astype(int)
            if is_first:
                illustration[cut]=np.select([high,low],ARMS,default='other')
                illustration[cut+'_held']=np.select(strict,ARMS,default='other')
                for j,active in enumerate([high,low,~(high|low)]):
                    tag0=ARMS[j] if j<2 else 'other'
                    first.append(dict(cut=cut,arm=tag0,n=active.sum(),
                            reselected=int((active&strict[j]).sum()) if j<2 else np.nan,
                            repeated_direction=int((active&signs[j]).sum()) if j<2 else np.nan,
                            **{field:int(x[field][active].sum()) for field in OUTCOMES}))
            for method in ['raw','adjusted']:
                meta=dict(cut=cut,method=method,**ident)
                if not (high.any() and low.any()):
                    fail.append(dict(**meta,n_high=high.sum(),n_low=low.sum(),reason='No eligible sites'))
                    continue
                if method=='raw':
                    w=np.column_stack([high/high.sum(),low/low.sum()])
                    err=np.nan
                else:
                    try:
                        w,err=overlap(q,high,low,fields)
                    except (BalanceFailure,PerfectSeparationWarning) as why:
                        fail.append(dict(**meta,n_high=high.sum(),n_low=low.sum(),reason=str(why)))
                        continue
                reports=group_summary(q,dict(**meta,max_smd=err),w,x,[high,low],strict,signs,fields)
                support.extend(reports)
                accum[cut,method].append(w)
        if ident['rotation']==35:
            print('Completed',ident['split'],'cumulative failures',len(fail),flush=True)
    prefix='residue_'+phase+'_'
    f=pd.DataFrame(fail) if fail else pd.DataFrame(columns=['cut','method','split','rotation','reason'])
    s=pd.DataFrame(support)
    assert len(s)+2*len(f)==2*144*len(LIMITS)*2
    write(f,TAB/(prefix+'failed.tsv'))
    write(s,TAB/(prefix+'support.tsv.gz'))
    write(illustration,TAB/(prefix+'illustration.tsv.gz'))
    write(pd.DataFrame(first),TAB/(prefix+'first_counts.tsv'))
    x['profile_all']=np.select([(x.all_me1<-.25)&(x.all_tri<-.1)&(x.all_k>.1),
                                 (x.all_me1<-.25)&(x.all_tri<-.1)&(x.all_k<-.1)],ARMS,default='other')
    write(x,TAB/(prefix+'sites.tsv.gz'))
    write(x[x.in_760.eq(1)],TAB/(prefix+'genes.tsv'))
    print('Unweighted reference groups',flush=True)
    print(pd.DataFrame(first).to_string(index=False),flush=True)
    panel=list(data(d))
    draw=chromosome_draws(d.chrom.to_numpy())
    effects=[];libraries=[];rates=[];weights=[];means=[]
    for (cut,method),v in accum.items():
        print('Supported',cut,method,len(v),'of 144',flush=True)
        if len(v)!=144:
            continue
        avg=np.mean(v,axis=0)
        np.testing.assert_allclose(avg.sum(axis=0),1.)
        key=dict(cut=cut,method=method)
        weights.append(pd.DataFrame(avg,columns=ARMS).assign(**key,landmark=d.landmark))
        for field in OUTCOMES:
            event=x[field].to_numpy(dtype='f8')
            info,_=frequencies(x,avg,event,dict(**key,event=field),draw)
            rates.append(info)
        result,measure=measured(avg,panel,draw,key)
        effects.extend(result);libraries.extend(measure)
        group=s[(s.cut==cut)&(s.method==method)]
        for j,label in enumerate(ARMS):
            a=group[group.arm==label]
            quality=dict(across_sites=(avg[:,j]>0).sum(),effective_total=1./(avg[:,j]@avg[:,j]),
                      n_min=a.n.min(),n_max=a.n.max(),ess_min=a.effective.min(),
                      min_confirm=a.n_held.min(),max_confirm=a.n_held.max())
            columns=['held_weighted','held_sign_weighted','use_me1','use_tri','use_k','held_me1','held_tri',
                'held_k','held_subtract_A','held_subtract_B','ac_d','ub_d','window_ctrl','initial_rna']
            means.append(dict(**key,arm=label,**quality,**a[columns].mean().to_dict()))
    if not weights:
        raise ValueError('All designs unsupported')
    table=pd.DataFrame(effects)
    write(table,TAB/(prefix+'effects.tsv'))
    write(pd.concat(libraries,ignore_index=True),TAB/(prefix+'samples.tsv.gz'))
    write(pd.DataFrame(means),TAB/(prefix+'groups.tsv'))
    write(pd.DataFrame(rates),TAB/(prefix+'rates.tsv'))
    write(pd.concat(weights,ignore_index=True),TAB/(prefix+'weights.tsv.gz'))
    print(table[table.scale.eq('meanlog')].pivot(index=['cut','method'],columns='outcome',values='estimate').round(4).to_string())


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('stage',choices=['initial','ub'])
    run(p.parse_args().stage)
