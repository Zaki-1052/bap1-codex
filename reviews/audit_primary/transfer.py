# reviews/audit_primary/transfer.py
"""Evaluate both assay strand differences with unchanged full-window matching weights."""
from collections import defaultdict
from itertools import product
import numpy as np
import pandas as pd
from scipy.stats import t
from inputs import ROOT, read_panel, record, save, screens, tsv


def measurement(idx,evo,n,em,k,early=None):
    # Equal strand means deliberately differ from the broader window study.
    p=lambda label:100*evo[label][idx].astype(float)/n[label][idx,:,None]
    y=p(k)
    measured=dict(T=y[:,:,2],M=y[:,:,0],H=y[:,:,1],
        EM=100*em[k][0][idx]/em[k][1][idx])
    if early is not None:
        young=p(early)
        measured.update(P12_T=young[:,:,2],P12_H=young[:,:,1])
    return measured


def fit(labels,c,m,w,x,chrom,strong):
    obs={}
    gaps={}
    for k in labels:
        records=[('ctrl',c[k])]
        if k in m:
            records.append(('d',m[k]-c[k]))
        for name,value in records:
            tag=k+'_'+name
            obs[tag+'_mean']=value.mean(1)
            gap=value[:,0]-value[:,1]
            gaps[tag+'_slope']=gap
            if strong:
                signed=np.sign(x[:,1])*gap
                assert np.all(abs(x[:,1])>=2)
                obs[tag+'_gap']=signed
                obs[tag+'_fav']=obs[tag+'_mean']+.5*signed
                obs[tag+'_other']=obs[tag+'_mean']-.5*signed
    z=np.column_stack(list(obs.values()))
    y=np.column_stack(list(gaps.values()))
    result=[]
    for drop in range(20):
        v=w*(chrom!=drop)
        assert v.sum()>0
        avg=v@z/v.sum()
        if not strong:
            a=np.sqrt(v[:,None])
            b,_,rank,_=np.linalg.lstsq(x*a,y*a,rcond=None)
            assert rank==x.shape[1]
            avg=np.r_[avg,b[1]]
        result.append(avg)
    names=list(obs) if strong else list(obs)+list(gaps)
    assert np.isfinite(result).all()
    return np.stack(result),names


def targets(sites):
    z=pd.read_parquet(record(ROOT/'acquisition/results/windows.parquet'),use_threads=False)
    wt=pd.read_parquet(record(ROOT/'regulatory_dna/results/gain_quadratic_main_weights.parquet'),use_threads=False)
    assert z.index.equals(pd.RangeIndex(len(z)))
    assert set(wt.contrast)=={'KR_vs_Ac'} and set(wt.direction)=={'gain'}
    key=['chrom','start']
    idx=pd.MultiIndex.from_frame(z[key]).get_indexer(pd.MultiIndex.from_frame(sites[key]))
    assert (idx[sites['tail']]>=0).all()
    kr=(z.k4_pool>=10)&(z.k4_d>.5)&(z.ring_pool>=10)&(z.ring_d>.5)
    ac=(z.ac_pool>=10)&(z.ac_d<-.5)
    for col,mask in [('flag_both',kr),('flag_ac_loss',ac)]:
        np.testing.assert_array_equal(z[col],mask)
    for e,a in product('12',repeat=2):
        s=e+a
        g=z['gain'+s]
        for prefix,mask in [('gain',g),('gain_both',g&kr),('gain_ac_loss',g&ac)]:
            np.testing.assert_array_equal(sites[prefix+s],(idx>=0)&mask.to_numpy()[idx])
    return z,wt,idx,kr,ac


def run():
    sites,lib,evo,n,em,x=read_panel()
    z,wt,idx,kr,ac=targets(sites)
    cal=tsv('regulatory_dna/results/calibration_gain_quadratic.tsv').set_index('name')
    both=(np.minimum.reduce([a.min(1) for a in n.values()]+[d.min(1) for _,d in em.values()])>=1)
    chrom=sites.chrom.str[3:].astype(int).to_numpy()
    adj=defaultdict(dict)
    details=[]
    names={}
    for s,sex,(ctrl,mut) in screens(lib):
        e,a=map(int,s)
        k=sex+str(3-a)
        early=lib.index[(lib.stage=='P12') & (lib.condition=='control') & lib.index.str.endswith(sex+'-'+str(3-e))].item()
        row=cal.loc['gain_quadratic_'+s+'_'+sex]
        assert lib.at[ctrl,'offset']==row.held_adult and lib.at[early,'offset']==row.held_early
        assert lib.at[mut,'offset']==row.held_adult+4
        for mode,model in [('raw','dyads'),('core','calibrated'),('common','full')]:
            wset=wt[(wt['mode']==mode)&(wt.model==model)&(wt.test_sex==sex)&(wt.adult==a)&(wt.early==e)]
            for arm,members in [('KR',kr&~ac),('Ac',ac&~kr)]:
                subset=z['gain'+s]&members
                wheld=wset[wset.case==(arm=='KR')]
                weights=np.zeros(len(z))
                if mode!='raw':
                    assert wheld.site.is_unique and subset.iloc[wheld.site].all()
                    np.testing.assert_allclose(wheld.weight.sum(),1)
                    weights[wheld.site]=wheld.weight
                else:
                    weights[subset]=1/subset.sum()
                eligible=sites['tail'].values & both & (idx>=0)&(weights[idx]>0)
                for label in ['all','strong']:
                    i=np.flatnonzero(eligible & ((abs(x[:,1])>=2) if label=='strong' else True))
                    u=idx[i]
                    unique=np.unique(u)
                    support=weights[unique]
                    window=support.sum()
                    if mode=='raw':
                        v=np.ones(len(i))/len(i)
                    else:
                        v=weights[u]/np.bincount(u)[u]
                        np.testing.assert_allclose(np.bincount(u,v)[unique],support)
                    ess=window**2/(support@support)
                    c=measurement(i,evo,n,em,ctrl,early)
                    m=measurement(i,evo,n,em,mut)
                    fits,tags=fit(c.keys(),c,m,v,x[i],chrom[i],label=='strong')
                    names.setdefault(label,tags)
                    assert names[label]==tags
                    adj[mode,arm,label][s,k]=fits
                    details.append(dict(mode=mode,arm=arm,label=label,screen=s,pair=k,
                        sites=len(i),windows=len(unique),original_windows=np.count_nonzero(weights),
                        mass=window,retained_window_ess=ess,**dict(zip(names[label],fits[0]))))
    rows=[]
    for mode,arm,label in product(['raw','core','common'],['KR','Ac','KR_minus_Ac'],['all','strong']):
        if arm=='KR_minus_Ac':
            by={key:f-adj[mode,'Ac',label][key] for key,f in adj[mode,'KR',label].items()}
        else:
            by=adj[mode,arm,label]
        assert len(by)==8
        avg=np.mean(list(by.values()),axis=0)
        per={pair:np.mean([f[0] for (_,tag),f in by.items() if tag==pair],axis=0) for pair in ['M1','M2','F1','F2']}
        np.testing.assert_allclose(np.mean(list(per.values()),axis=0),avg[0],atol=1.e-8)
        hw=t.ppf(.975,18)*np.sqrt(18)*avg[1:].std(axis=0)
        for j,key in enumerate(names[label]):
            rows.append(dict(mode=mode,arm=arm,label=label,item=key,value=avg[0,j],
                lo=avg[0,j]-hw[j],hi=avg[0,j]+hw[j],**{k:v[j] for k,v in per.items()}))
    summary=pd.DataFrame(rows)
    data=pd.DataFrame(details)
    orig=tsv('evoc_strands/results/rates.tsv.gz')
    for arm,group in [('KR','gain_KR'),('Ac','gain_Aclow')]:
        for field,side in product(['T','M','H','EM'],['favored','other','mean','gap']):
            k=field+'_d_'+('fav' if side=='favored' else side)
            source=orig.query("group==@group and rule=='joint1' and method=='strong' and effect=='adult' and chemical==@field and side==@side")
            audit=summary[(summary['mode']=='raw')&(summary.arm==arm)&(summary.label=='strong')&(summary['item']==k)]
            cols=['value','lo','hi','M1','M2','F1','F2']
            np.testing.assert_allclose(source[cols],audit[cols],atol=1e-8)
    save(summary,'transfer.tsv')
    save(data,'assignments.tsv')
    print('verified all 32 raw joint1 contrasts, intervals, and pair values')
    print(data.groupby(['mode','arm','label'])[['sites','windows','mass','retained_window_ess']].agg(['min','max']).round(3).to_string())
    selected=['T_d_slope','EM_d_slope','T_d_mean','EM_d_mean','T_d_gap','EM_d_gap','T_d_fav','T_d_other','M_d_gap','H_d_gap','T_ctrl_mean','H_ctrl_mean']
    print(summary[summary['item'].isin(selected)&(summary['mode']!='raw')].round(3).to_string(index=False))


if __name__=='__main__':
    run()
