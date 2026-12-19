# investigations/polycomb/code/flat_groups.py
"""Select H3K27ac summits by H2AK119ub change in half the preparations and check the other half."""
import argparse
from itertools import product

import numpy as np
import pandas as pd

from anchors import fetch, read_panel
from cross_design import NoSupport, balance
from cross_groups import RESPONSE, SHARED, PAIRED_U, PAIRED_K, arms
from cross_outcomes import ORDER
from helpers import TAB, read, write, tracknames
from k36_six import pairs
from mask_intervals import Hidden, get_mask
from side_response import K36_ALL


def positions():
    d=read_panel('ac','local','all')
    d=d[d.epi_ac & ~d.epi_me3].reset_index(drop=True)
    n=read_panel('ac','near','all').set_index('landmark').loc[d.landmark]
    assert np.array_equal(d.chrom,n.chrom) and np.array_equal(d.center,n.center)
    for k in ['ub_c','ub_d','ac_c','ac_d']:
        d['n_'+k]=n[k].to_numpy()
    d['gc']=n.gc.to_numpy()
    d['lnref']=np.log1p(n.nref.to_numpy())
    d['lntss']=np.log1p(d.tss_dist.to_numpy())
    available=d[[k for k in SHARED+RESPONSE+PAIRED_U if k not in ['hidden','baseline']]].notna().all(axis=1)
    x=d[available].reset_index(drop=True)
    assert x.landmark.is_unique
    print('eligible',len(d),'available',len(x),'excluded',len(d)-len(x),flush=True)
    mask=get_mask()
    hidden=np.empty(len(x))
    for c,idx in x.groupby('chrom').indices.items():
        v=x.center.to_numpy(dtype='i8')[idx]
        hidden[idx]=Hidden(mask[c]).covered(v-2000,v+2001)/4001
    x['hidden']=hidden
    assert x.hidden.between(0,1).all()
    return x


def input_matrices(x):
    names=tracknames('ub','ctrl')+tracknames('ub','mut')
    lab=read(TAB/'plot_best.tsv').query("mark=='ub'").sort_values(['condition','sheet_rep'])
    assert lab['plot'].to_list()==names and len(names)==12
    assert lab.reciprocal.all() and lab.genotype_matches.all()
    assert lab.sheet_rep.to_list()==list(range(1,7))*2
    matrices=[]
    for area,prefix in [('local',''),('near','n_')]:
        v=fetch('ac',area,columns=['row',*names,*K36_ALL]).set_index('row').loc[x.row]
        u=np.log2(1+v[names].to_numpy(dtype='f8')).reshape(len(x),2,6)
        np.testing.assert_allclose(u[:,0].mean(axis=1),x[prefix+'ub_c'],atol=1.e-6)
        np.testing.assert_allclose((u[:,1]-u[:,0]).mean(axis=1),x[prefix+'ub_d'],atol=1.e-6)
        matrices.append(u)
        if area=='local':
            k=np.log2(1+v[K36_ALL].to_numpy(dtype='f8')).reshape(len(x),2,6)
            known=[0,1,2,4,5]
            np.testing.assert_allclose((k[:,1,known]-k[:,0,known]).mean(axis=1),x.k36me2_d,atol=1.e-6)
    return matrices,k


def partitions():
    for j,s in enumerate(product([0,1],[2,3],[4,5])):
        a=np.asarray(s)
        b=np.setdiff1d(np.arange(6),a)
        assert len(a)==len(b)==3 and sorted([*a,*b])==list(range(6))
        yield j,a,b


def partition_name(a):
    return ','.join(str(i+1) for i in a)


def assignment(x,values,source,held,pooled):
    d=x.copy()
    for prefix,u in zip(['','n_'],values,strict=True):
        z=u[:,:,source]
        y=u[:,:,held]
        d[prefix+'ub_c']=z.mean(axis=(1,2)) if pooled else z[:,0].mean(axis=1)
        d[prefix+'ub_d']=(z[:,1]-z[:,0]).mean(axis=1)
        d[prefix+'checked']=(y[:,1]-y[:,0]).mean(axis=1)
        d[prefix+'check_c']=y[:,0].mean(axis=1)
    # No outcome, peak call or validation value enters the assignment.
    return d


def designs(sensitivity):
    if sensitivity:
        yield 'split',.05,False,True,list(pairs('balanced'))
    else:
        complete=[(np.arange(6),None,None)]
        yield 'raw',.05,False,False,complete
        yield 'matched',.05,False,True,complete
        yield 'narrow',.025,False,True,complete
        yield 'pooled',.05,True,True,complete


def record_probes(q,y,signature,means):
    for variable in ['score','validation','ub_d','n_ub_d','checked','n_checked','check_c','n_check_c',
                     'ub_c','n_ub_c','ac_d','n_ac_d','baseline','hidden','me3_c','e_me3_c']:
        if variable=='validation' and signature['method']!='split':
            continue
        a=q.weights.T@y[variable].to_numpy(dtype='f8')
        means.append(dict(**signature,variable=variable,**dict(zip(ORDER,a,strict=True)),
                          low=a[1]-a[0],high=a[3]-a[2],difference=(a[3]-a[2])-(a[1]-a[0]),
                          response_shift=(a[3]+a[2]-a[1]-a[0])/2))


def run(which):
    x=positions()
    values,k36=input_matrices(x)
    saved=[];support=[];failures=[];checks=[];means=[];validation=[]
    for fold,source,held in partitions():
        if which!='all' and fold!=int(which):
            continue
        for method,halfwidth,pooled,fit,partitions_k in designs(which!='all'):
            d=assignment(x,values,source,held,pooled)
            positive=d.ub_d.ge(.20).to_numpy()
            flat=d.ub_d.abs().le(halfwidth).to_numpy()
            assert not np.any(positive&flat)
            indices=np.flatnonzero(positive|flat)
            local=d.loc[indices].reset_index(drop=True).copy()
            local['positive']=positive[indices]
            key=dict(fold=fold,method=method,assignment=partition_name(source),verification=partition_name(held))
            totals=dict(eligible=len(d),gain=int(positive.sum()),flat=int(flat.sum()),
                        excluded=int((~(positive|flat)).sum()),halfwidth=halfwidth,
                        minimum_gain=.20,pooled=pooled)
            # K36 selection and validation involve different measurements than H2AK119ub.
            # Earlier ages and H3K27me3 signals enter only the downstream report.
            w=np.zeros((len(x),4),dtype='f8')
            supported=0
            for j,(a,b,t) in enumerate(partitions_k):
                selected,y,g,lo,hi=arms(local,k36[indices],a,b,t)
                stamp=dict(**key,partition=j)
                identity=dict(**stamp,**totals,n=len(y),p25=lo,p75=hi,k36_assign=partition_name(a),
                              k36_baseline=partition_name(b) if b is not None else '',
                              k36_check=partition_name(t) if t is not None else '')
                spec=[SHARED+RESPONSE,PAIRED_U,PAIRED_K] if fit else []
                try:
                    q=balance(y,g,*spec)
                except NoSupport as exc:
                    failures.append(dict(**identity,reason=str(exc)))
                    continue
                ess=1/(q.weights**2).sum(axis=0)
                for i,n in enumerate(np.bincount(g)):
                    identity['n'+str(i)]=int(n)
                    identity['ess'+str(i)]=ess[i]
                support.append(dict(**identity,**q.status))
                record_probes(q,y,stamp,means)
                if fit:
                    checks.append(q.constraints.assign(**stamp))
                w[indices[selected]]+=q.weights
                supported+=1
            print(key,totals,'usable',supported,'of',len(partitions_k),flush=True)
            if not supported:
                continue
            w/=supported
            np.testing.assert_allclose(w.sum(axis=0),np.ones(4),atol=1.e-8)
            assert np.all(w[~flat,:2]==0) and np.all(w[~positive,2:]==0)
            saved.append(pd.DataFrame(w,columns=ORDER).assign(**key,landmark=d.landmark,
                       supported=supported,fold_n=len(partitions_k),change=d.ub_d,held_change=d.checked))
            tmp=values[0]
            for j in held:
                a=w.T@tmp[:,0,j]
                b=w.T@tmp[:,1,j]
                c=w.T@np.expm1(np.log(2.)*tmp[:,0,j])
                m=w.T@np.expm1(np.log(2.)*tmp[:,1,j])
                assert np.min([c,m])>0
                for idx,label in enumerate(ORDER):
                    validation.append(dict(**key,held_pair=j+1,group=label,control_log=a[idx],mutant_log=b[idx],
                         control=c[idx],mutant=m[idx],mean_log_difference=b[idx]-a[idx],
                         log_mean_ratio=np.log2(m[idx]/c[idx])))
    prefix='flat_'+which+'_'
    failed=pd.DataFrame(failures)
    if failed.empty:
        failed=pd.DataFrame(columns=['fold','method','partition','reason'])
    write(failed,TAB/(prefix+'unsupported.tsv'))
    if not saved:
        raise NoSupport('No usable partition in this stage. See the saved failure table.')
    a=pd.DataFrame(support)
    print(a.groupby('method').agg(n=('partition','size'),worst=('max_smd','max'),ess=('minimum_ess','min')).to_string())
    b=pd.DataFrame(means)
    print(b[b.variable.isin(['ub_d','checked','score','validation'])].groupby(['method','variable'])[ORDER].mean().round(4).to_string())
    write(a,TAB/(prefix+'support.tsv'))
    write(b,TAB/(prefix+'means.tsv.gz'))
    write(pd.DataFrame(validation),TAB/(prefix+'validation.tsv'))
    if checks:
        write(pd.concat(checks,ignore_index=True),TAB/(prefix+'balance.tsv.gz'))
    z=pd.concat(saved,ignore_index=True)
    write(z[z[ORDER].sum(axis=1).gt(0)],TAB/(prefix+'weights.tsv.gz'))
    if which=='all':
        cols=['landmark','chrom','center','row','held','ub_gain','ub_loss','epi_ac','epi_me3',
              'hidden','ac_c','ac_d','atac_c','me3_c','e_me3_c','ub_c','ub_d','k36me2_d','n_ub_c',
              'n_ac_c','n_ub_d','n_ac_d','gc','lnref','lntss','protein_body','cgi']
        write(x[cols],TAB/'flat_positions.tsv.gz')


if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('which',choices=['all']+list(map(str,range(8))))
    run(cli.parse_args().which)
