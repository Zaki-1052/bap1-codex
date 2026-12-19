# investigations/polycomb/code/cross_groups.py
"""Construct four comparable groups for the activity, ubiquitin and K36 response question."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd

from anchors import center_window,fetch,overlap_mask,read_panel
from cross_design import NoSupport,balance,direct_test
from helpers import AUTO,TAB,OUT,point,read,write
from k36_six import pairs
from mask_intervals import get_mask, Hidden
from side_response import K36_ALL

# In addition to the main control-acetylated H2AK119ub panel use a normal
# independent H3K27ac assay and two different types of genomic landmarks.
LABELS={'primary':'ub','external':'ub','acetyl':'ac','access':'atac','amount':'ub'}
SHARED=['ub_c','ac_c','atac_c','n_ub_c','n_ac_c','gc','lnref','hidden','lntss','protein_body','cgi','baseline']
RESPONSE=['ac_d','n_ac_d']
PAIRED_U=['ub_d','n_ub_d']
PAIRED_K=['score','score_squared']


def cohort(name):
    landmark=LABELS[name]
    d=read_panel(landmark,'local','all')
    active=d.ext_ac_P60.eq(2) if name=='external' else d.epi_ac
    x=d[active&~d.epi_me3].copy().reset_index(drop=True)
    n=read_panel(landmark,'near','all').set_index('landmark').loc[x.landmark]
    assert np.array_equal(n.chrom,x.chrom)
    for k in ['ub_c','ub_d','ac_c','ac_d']:
        x['n_'+k]=n[k].to_numpy()
    x['gc']=n.gc.to_numpy()
    x['lnref']=np.log1p(n.nref.to_numpy())
    x['lntss']=np.log1p(x.tss_dist.to_numpy())
    available=x[['ub_c','ub_d','ac_c','ac_d','atac_c','lnref','lntss','gc','protein_body','cgi']].notna().all(axis=1)
    a=read(OUT/'ub.tsv.gz')
    p=a[a.clean&a.direction.eq('gain')&a.valid_summit].copy()
    in_window=overlap_mask(center_window(x,4001),point(p))
    if name=='amount':
        lo,hi=x.ub_d.quantile([.25,.75])
        positive=x.ub_d.ge(hi)
        other=x.ub_d.le(lo)
        assert not (positive&other).any()
    elif landmark=='ub':
        positive=x.direction.eq('gain')
        other=x.direction.eq('other')&~in_window
    else:
        positive=x.ub_gain&~x.ub_loss
        other=~x.ub_gain&~x.ub_loss&~in_window
    assert not (positive&other).any()
    x['positive']=positive
    selected=x[available&(positive|other)].reset_index(drop=True).copy()
    print(name,'active eligible',len(x),'complete',available.sum(),'higher',selected.positive.sum(),
          'comparison',(~selected.positive).sum(),'ambiguous or excluded',len(x)-len(selected),flush=True)
    masks=get_mask()
    hidden=np.empty(len(selected))
    for c,i in selected.groupby('chrom').indices.items():
        v=selected.center.to_numpy()[i]
        hidden[i]=Hidden(masks[c]).covered(v-2000,v+2001)/4001
    selected['hidden']=hidden
    if name=='primary':
        y=read(TAB/'visibility_summit.tsv.gz').set_index('landmark')
        q=selected[selected.positive]
        np.testing.assert_allclose(q.hidden,y.loc[q.landmark,'fraction'])
    labs=fetch(landmark,'local',columns=['row',*K36_ALL]).set_index('row').loc[selected.row]
    m=np.log2(1+labs[K36_ALL].to_numpy(dtype='f8')).reshape(len(selected),2,6)
    # Check the exact indexing of all earlier, unambiguous five-pair measurements.
    known=[0,1,2,4,5]
    np.testing.assert_allclose((m[:,1,known]-m[:,0,known]).mean(axis=1),selected.k36me2_d,atol=1e-6)
    return selected,m


def partitions(name):
    yield 'all',0,np.arange(6),None,None
    if name in ['primary','amount']:
        for j,(s,b,t) in enumerate(pairs('balanced')):
            yield 'split',j,s,b,t


def arms(x,mat,sel,ref,held):
    score=(mat[:,1,sel]-mat[:,0,sel]).mean(axis=1)
    values=x.copy()
    values['score']=score
    values['score_squared']=score**2
    # In the split comparison, use other animals for starting K36 and a final two
    # pairs to check that the separation persists without reuse of baseline animals.
    if ref is None:
        values['baseline']=mat.mean(axis=(1,2))
        values['validation']=np.nan
    else:
        values['baseline']=mat[:,0,ref].mean(axis=1)
        values['validation']=(mat[:,1,held]-mat[:,0,held]).mean(axis=1)
    lo,hi=np.quantile(score,[.25,.75])
    assert hi>lo
    include=(score>=hi)|(score<=lo)
    y=values[include].copy()
    positions=np.flatnonzero(include)
    group=2*y.positive.to_numpy(dtype='i4')+(y.score.to_numpy()>=hi)
    assert all(len(group[group==j])>0 for j in range(4))
    return positions,y,group,lo,hi


def one(panel):
    d,m=cohort(panel)
    records=[];unsupported=[];checks=[];out=[];means=[]
    stored={}
    for scheme,idx,s,b,t in partitions(panel):
        pos,y,g,p25,p75=arms(d,m,s,b,t)
        if scheme=='all':
            direct_test(y,g)
        for method in ['raw','baseline','matched']:
            context=dict(panel=panel,method=method,definition=scheme,split=idx,source=','.join(map(str,s+1)),
                         anchors=len(d),n=len(g),lower=p25,upper=p75)
            if scheme=='split':
                context.update(control=','.join(map(str,b+1)),held=','.join(map(str,t+1)))
            spec=[] if method=='raw' else [SHARED+(RESPONSE if method=='matched' else []),PAIRED_U,PAIRED_K]
            try:
                q=balance(y,g,*spec)
            except NoSupport as exc:
                unsupported.append(dict(**context,reason=str(exc)))
                print('unsupported',panel,scheme,method,idx,str(exc),flush=True)
                continue
            counts=np.bincount(g)
            ess=1/(q.weights**2).sum(axis=0)
            for arm in range(4):
                context['n'+str(arm)]=int(counts[arm]);context['ess'+str(arm)]=ess[arm]
            records.append(dict(**context,**q.status))
            v=q.weights
            stamp=dict(panel=panel,method=method,definition=scheme,split=idx)
            if not q.constraints.empty:
                checks.append(q.constraints.assign(**stamp))
            for k in SHARED+RESPONSE+PAIRED_U+PAIRED_K+['validation']:
                if k=='validation' and scheme=='all':
                    continue
                obs=v.T@y[k].to_numpy(dtype=float)
                means.append(dict(**stamp,variable=k,lowU_lowK=obs[0],lowU_highK=obs[1],
                     highU_lowK=obs[2],highU_highK=obs[3],k_contrast_low=obs[1]-obs[0],
                     k_contrast_high=obs[3]-obs[2],cross=(obs[3]-obs[2])-(obs[1]-obs[0])))
            w=np.zeros((len(d),4))
            w[pos]=v
            stored.setdefault((scheme,method),[]).append(w)
        if scheme=='all' or idx%6==5:
            print(panel,scheme,idx,'completed fits',len(records),flush=True)
    for (scheme,method),matrices in stored.items():
        weights=np.mean(matrices,axis=0)
        np.testing.assert_allclose(weights.sum(axis=0),1.)
        assert np.all(weights[d.positive,:2]==0) and np.all(weights[~d.positive,2:]==0)
        out.append(pd.DataFrame(weights,columns=['lowU_lowK','lowU_highK','highU_lowK','highU_highK']).assign(
                 **dict(panel=panel,method=method,definition=scheme,usable_splits=len(matrices),landmark=d.landmark,
                        chrom=d.chrom,center=d.center,positive=d.positive)))
    prefix='cross_'+panel
    report=pd.DataFrame(records)
    print(report.groupby(['definition','method']).agg(n=('split','size'),min_ess=('minimum_ess','min'),
                gap=('max_smd','max'),largest=('maximum_weight','max'),success=('converged','sum')).round(6).to_string())
    summaries=pd.DataFrame(means)
    cols=['definition','method','variable']
    key=summaries[summaries.variable.isin(['score','validation','ub_d','ac_d','hidden'])].groupby(cols).mean(numeric_only=True)
    print(key[['lowU_lowK','lowU_highK','highU_lowK','highU_highK','cross']].round(4).to_string())
    if not checks:
        raise NoSupport('No matched supports in cohort')
    write(report,TAB/f'{prefix}_support.tsv')
    write(summaries,TAB/f'{prefix}_means.tsv.gz')
    write(pd.concat(checks,ignore_index=True),TAB/f'{prefix}_balance.tsv.gz')
    write(pd.concat(out,ignore_index=True),TAB/f'{prefix}_weights.tsv.gz')
    failed=pd.DataFrame(unsupported)
    if not unsupported:
        failed=pd.DataFrame(columns=['panel','method','definition','split','reason'])
    write(failed,TAB/f'{prefix}_unsupported.tsv')
    cols=['landmark','chrom','center','positive','held','epi_ac','epi_me3','hidden','ac_c','ac_d','ub_c','ub_d',
          'e_me3_c','me3_c','me3_d','k36me2_d','gc','lnref','lntss','protein_body','cgi','atac_c','pc_c']
    write(d[cols],TAB/f'{prefix}_positions.tsv.gz')


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('panel',choices=list(LABELS))
    one(parser.parse_args().panel)
