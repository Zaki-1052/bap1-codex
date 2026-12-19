# investigations/tet_reference/code/history_lab.py
"""Evaluate lab DNA on PC reference-distribution overlap weights.
Repeat PC effects after changing TKO quality choices only.
"""
from history_balance import *
import sys
PAIRS=[('pc_late','pc_early'),('pc_late','pc_both'),('pc_late_p7_0','pc_late_p7_2'),('frank_late','frank_early'),('gc_late','gc_early'),('gc_late_pc_late','gc_late_pc_neither')]
SETS=sorted(set(sum([list(q) for q in PAIRS],[])))
SAMPLES=[f'lib{i}' for i in range(16)]
MODES_ALT=['all','late','late_q20']

def site_context(chrom,q):
    p,x,ev=get_grid(chrom)
    ref=x[:,::-1,1,:].reshape(-1,2).clip(0)
    ok=np.isfinite(ref[:,0])
    d=(np.searchsorted(p,p+101)-np.searchsorted(p,p-100))
    bins=lambda x:np.digitize(x,[.15,.50,.85])
    strata=16*np.digitize(d,[3,6,10]).repeat(2)+4*bins(ref.sum(1))+bins(ref[:,0])
    intervals=list(indexsets(p,q[q.chrom==chrom]))
    out=[]
    for (name,win),i in intervals:
        r=(2*i[:,None]+np.arange(2)).ravel()
        u=r[ok[r]]
        out.append((dict(chrom=chrom,group=name,window=win,stratum=np.arange(64)),u,strata[u]))
    return out,ev,ok

def collect(q,chrom,alternate):
    parts,ev,ok=site_context(chrom,q)
    out=[]
    if alternate:
        for spec in MODES_ALT:
            counts=[]
            for run in ORDER[:2]:
                with np.load(K/'unfiltered'/run/f'{chrom}.npz') as f:
                    counts.append(f[f'r1_{spec}'])
            for meta,i,g in parts:
                data={}
                for lab,values in zip(LABELS,counts):
                    a=values[i]
                    data[lab+'_n']=np.bincount(g,weights=a.sum(1),minlength=64)
                    data[lab+'_c']=np.bincount(g,weights=a[:,1],minlength=64)
                out.append(pd.DataFrame({**meta,**data,'quality':spec}))
    else:
        n=ok.reshape(-1,2).sum(1)
        measured=(ev[:,:,0]>=0).all(1)
        for meta,i,g in parts:
            j=i//2
            w=measured[j]/n[j]
            obs=np.bincount(g,weights=w,minlength=64)
            data=dict(n=obs)
            # Each dyad contributes unit total weight, split over P7 strands.
            for k,lab in enumerate(SAMPLES):
                for c,key in enumerate(['m','h']):
                    data[lab+'_'+key]=np.bincount(g,weights=w*ev[j,k,c],minlength=64)/10
            out.append(pd.DataFrame({**meta,**data}))
    print('collected',chrom,flush=True)
    return pd.concat(out,ignore_index=True)

def weights(n,lab_n):
    total=n.sum(0)
    active=(total>0).all((1,2,3))&(lab_n.sum(0)>0).all((1,2))
    desired=1/(1/total[active]).sum((1,2,3))
    # Each history-window and each chemistry channel has identical
    # stratum proportions when evaluated without resampling.
    pc=desired[:,None,None,None]/total[active]
    lab=desired[:,None,None]/lab_n.sum(0)[active]
    assert np.allclose((total[active]*pc).sum(0),desired.sum())
    assert np.allclose((lab_n.sum(0)[active]*lab).sum(0),desired.sum())
    return active,pc,lab

def compare(sites,assays,mode,adjust):
    rows=[];supports=[]
    draws=np.vstack([np.ones(19),BOOT])
    tests={}
    for pair in PAIRS:
        hist=tuple(pair); win=['core','flank']
        pc=profile(assays,hist,win)
        idx=pd.MultiIndex.from_product([AUTO,range(64),hist,win])
        matched=sites.set_index(['chrom','stratum','group','window']).reindex(idx,fill_value=0)
        labn=matched.n.to_numpy().reshape(19,64,2,2)
        active,pw,lw=weights(pc['n'],labn)
        denpc=(pc['n'][:,active]*pw).sum(1)
        denlab=(labn[:,active]*lw).sum(1)
        def roll(a):
            return np.tensordot(draws,a,axes=1)
        rates=100*roll((pc['c'][:,active]*pw).sum(1))/roll(denpc)
        lab={}
        for met in ['m','h']:
            x=matched[[k+'_'+met for k in SAMPLES]].to_numpy().reshape(19,64,2,2,16)
            lab[met]=roll((x[:,active]*lw[...,None]).sum(1))/roll(denlab)[...,None]
        lab['s']=lab['m']+lab['h']
        meta=dict(mode=mode,quality=adjust,late=pair[0],other=pair[1],strata=active.sum())
        for i,key in enumerate(pair):
            for j,area in enumerate(win):
                n=labn.sum(0)[active,i,j]
                w=lw[:,i,j]
                supports.append(dict(**meta,group=key,window=area,eligible=labn.sum((0,1))[i,j],used=n.sum(),effective_dyads_approx=(n@w)**2/(n@(w*w))))
        def record(s,met,chem):
            if chem=='lab':
                r=s
                s=(r[...,12:16]-r[...,8:12]).mean(3)
                within=r[0,...,12:16]-r[0,...,8:12]
                pairs=(within[0,0]-within[0,1])-(within[1,0]-within[1,1])
                extra={f'pair{i}':v for i,v in enumerate(pairs)}
                from scipy.stats import t
                half=t.ppf(.975,3)*pairs.std(ddof=1)/2
                extra.update(pool_lo=pairs.mean()-half,pool_hi=pairs.mean()+half)
            else:extra={}
            first=(s[:,0,0]-s[:,0,1]);second=(s[:,1,0]-s[:,1,1])
            diff=first-second
            if pair in PAIRS[:1]+PAIRS[3:5]:
                tests[pair[0],chem,met]=(diff,pairs.copy() if chem=='lab' else None)
            lo,hi=np.quantile(diff[1:],[.025,.975])
            rows.append(dict(**meta,source=chem,mark=met,spatial_late=first[0],spatial_other=second[0],difference=diff[0],lo=lo,hi=hi,**extra))
        for chem,ct in [('pc_vs_WT1',rates[...,2:4]),('pc_vs_WT2',rates[...,4:]),('pc_vs_mean',.5*(rates[...,2:4]+rates[...,4:]))]:
            v=rates[...,:2]-ct
            for met,a in [('m',v[...,0]),('s',v[...,1]),('h',v[...,1]-v[...,0])]:
                record(a,met,chem)
        for met in lab:record(lab[met],met,'lab')
    for ref in ['frank_late','gc_late']:
        for chem in ['pc_vs_mean','pc_vs_WT1','pc_vs_WT2','lab']:
            for mark in ['m','h','s']:
                a,p=tests['pc_late',chem,mark];b,q=tests[ref,chem,mark]
                diff=a-b
                lo,hi=np.quantile(diff[1:],[.025,.975])
                extra={}
                if p is not None:
                    from scipy.stats import t
                    within=p-q
                    assert np.isclose(within.mean(),diff[0])
                    half=t.ppf(.975,3)*within.std(ddof=1)/2
                    extra={f'pair{i}':v for i,v in enumerate(within)}
                    extra.update(pool_lo=within.mean()-half,pool_hi=within.mean()+half)
                rows.append(dict(mode=mode,quality=adjust,late='pc_split',other=ref+'_split',strata=np.nan,source=chem,mark=mark,spatial_late=a[0],spatial_other=b[0],difference=diff[0],lo=lo,hi=hi,**extra))
    return rows,supports

def main(alternate):
    q=targets()
    q=q[q.group.isin(SETS)]
    tag='alternate' if alternate else 'primary'
    if '--cached' in sys.argv:
        d=pd.read_parquet(O/f'history_{tag}_bins.parquet')
    else:
        d=pd.concat([collect(q,ch,alternate) for ch in AUTO],ignore_index=True)
        d.to_parquet(O/f'history_{tag}_bins.parquet')
    inputs=pd.read_parquet(O/'direct_bins.parquet')
    subset=inputs[inputs.group.isin(SETS)].copy()
    stages=[];counts=[]
    if not alternate:
        for mode,g in subset.groupby('mode'):
            a,b=compare(d,g,mode,'q20');stages+=a;counts+=b
    else:
        sites=pd.read_parquet(O/'history_primary_bins.parquet')
        base=subset[subset['mode']=='r1']
        ids=['chrom','group','window','stratum']
        replace=[k+'_'+s for k in LABELS[:2] for s in ['n','c']]
        for key,x in d.groupby('quality'):
            active=base.drop(columns=replace).merge(x,on=ids,validate='one_to_one')
            assert len(active)==len(base)
            a,b=compare(sites,active,'r1',key);stages+=a;counts+=b
    tab=pd.DataFrame(stages)
    write(tab,O/f'history_{tag}_effects.tsv')
    write(pd.DataFrame(counts),O/f'history_{tag}_support.tsv')
    print(tab.query("mode=='r1' and source in ['lab','pc_vs_mean'] and mark=='h'").iloc[:,:12].round(2).to_string(index=False))

if __name__=='__main__': main('--alternate' in sys.argv)
