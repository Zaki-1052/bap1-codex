# investigations/gene_contacts/code/scale_support.py
"""How much of the top-fifth contrast coincides with strong local acetylation?"""
import numpy as np
import pandas as pd
from scale_strata import build,groups,SOURCES
from scale_change import profile,summary_samples
from inputs import TARGET,read,save,TRACK
from strength import interval,student

def sample_fields(mu):
    vals=summary_samples(mu)
    a={}
    for stage,(value,var,df) in vals.items():
        ci=student.ppf(.975,df)*np.sqrt(var)
        a.update({stage:value,stage+'_lo':value-ci,stage+'_hi':value+ci})
    return a

def unit_means(t,c,genes,ix,n,local):
    w=profile(t,local,False)
    signals={}
    means={}
    for side in ['high','low']:
        wt=w['within',side]*len(genes)
        np.testing.assert_allclose(np.bincount(ix,weights=wt),1.)
        for key in ['ac20','P21ratio','c_adult_ac','d_adult_ac','d_adult_ub','d_adult_atac']:
            signals[side+'_'+key]=groups(t[[key]].to_numpy(),ix,wt)[:,0]
        for key in ['T','M','H','F']:
            means[side+'_'+key]=groups(c[key],ix,wt)
    for key in ['T','M','H','F']:
        means['difference_'+key]=means['high_'+key]-means['low_'+key]
        means['all_'+key]=groups(c[key],ix,1/n[ix])
    return pd.DataFrame(signals),means

def cells(frame,local,hi,lo,res):
    # Effective pair count in a cell equals its smaller group. Retain every overlapping gene.
    labels=np.floor(frame[['high_'+local,'low_'+local]].to_numpy()/res)
    _,cell=np.unique(labels,axis=0,return_inverse=True)
    ca=np.bincount(cell,weights=hi)
    cb=np.bincount(cell,weights=lo)
    mass=np.minimum(ca,cb)
    have=mass[cell]>0
    a=hi*mass[cell]/np.maximum(ca[cell],1.)
    b=lo*mass[cell]/np.maximum(cb[cell],1.)
    np.testing.assert_allclose(np.bincount(cell,weights=a),np.bincount(cell,weights=b))
    return {'full':(hi*1.,lo*1.),'common':(hi*have*1.,lo*have*1.),'weighted':(a,b)}

def score(frame,m,a,b,tags,result):
    assert (a*b==0).all() and min(a.sum(),b.sum())>0
    for name,wt in [('top',a/a.sum()),('other',b/b.sum()),('top_minus_other',a/a.sum()-b/b.sum())]:
        fields={k:wt@frame[k].to_numpy() for k in frame}
        fields['signal_gap']=fields['high_'+tags['local']]-fields['low_'+tags['local']]
        info={**tags,'which':name,'top_n':int((a>0).sum()),'other_n':int((b>0).sum()),
              'top_neff':a.sum()**2/(a@a),'other_neff':b.sum()**2/(b@b),'mass':min(a.sum(),b.sum())}
        for key in ['H','F','T','M']:
            obs=wt@m['difference_'+key]
            fields2=sample_fields(obs)
            for arm in ['high','low']:
                vals=wt@m[arm+'_'+key]
                fields2['adult_'+arm]=vals[12:].mean()-vals[8:12].mean()
            for g,start in [('P12_ctrl',0),('P12_mut',4),('adult_ctrl',8),('adult_mut',12)]:
                fields2[g]=obs[start:start+4].mean()
            result.append({**info,'mark':key,**fields2,**fields})

def run():
    s,c,info,genes,ix,n,ch,panel=build()
    rna=groups(s[['adult_gc']].to_numpy(),ix,1/n[ix])[:,0]
    ixq=np.argsort(rna,kind='stable')
    rnahi=np.zeros(len(genes),bool)
    rnahi[ixq[-(len(genes)//5):]]=True
    assert rna[rnahi].min()>rna[~rnahi].max()
    rows=[];balance=[];data=[]
    for local in SOURCES:
        f,x=unit_means(s,c,genes,ix,n,local)
        f['rna']=rna
        f['log_n']=np.log(n)
        f['gene_signal']=panel[local]
        data.append(f.assign(gene=genes,local=local,top_RNA=rnahi))
        for ranking in SOURCES+['adult_gc']:
            if ranking=='adult_gc':
                q=1+4*rnahi
                design=[(-1,~rnahi),(5,rnahi)]
            else:
                q=panel[ranking+'_q'].to_numpy()
                design=[(-1,q<5),*((k,q==k) for k in range(1,6))]
            # Comparing top against each lower group or the rest uses the same pools.
            top=q==5
            for jj,keep in design:
                for k,obs in x.items():
                    mu=obs[keep].mean(0)
                    a=sample_fields(mu)
                    for sid,v in zip(info.sample_id,mu,strict=True):
                        rows.append(dict(local=local,gene_rank=ranking,fifth=jj,genes=keep.sum(),
                                         bins=int(n[keep].sum()),quantity=k,sample_id=sid,mean=v,**a))
            for opponent,other in [('remaining',q<5),('next',q==4)]:
                if not other.any():
                    continue
                for res in [.05,.1,.2]:
                    for tag,(a,b) in cells(f,local,top,other,res).items():
                        if tag=='full' and res!=.1: continue
                        tags=dict(local=local,gene_rank=ranking,comparator=opponent,width=res,match=tag)
                        score(f,x,a,b,tags,balance)
    z=pd.DataFrame(balance)
    v=pd.DataFrame(rows)
    save(z,'scale_overlap.tsv')
    save(v,'fifth_samples.tsv.gz')
    save(pd.concat(data,ignore_index=True),'scale_exposures.parquet')
    check=read(TARGET/'scale_fifths.tsv')
    test=v.loc[v.fifth.gt(0)&v.gene_rank.isin(SOURCES)&v.quantity.str.startswith('difference_')].copy()
    test['mark']=test.quantity.str[-1]
    for stage in ['adult','P12','interaction']:
        keys=['local','gene_rank','fifth','mark']
        target=check[(check.stage==stage)&check.mass.eq('equal')&check.fifth.gt(0)&check.mark.ne('S')]
        both=test.merge(target[keys+['mean']],on=keys,validate='many_to_one')
        assert len(both)==len(test)==1280
        np.testing.assert_allclose(both[stage],both.mean_y,atol=1e-10)
    print('Checked all primary group effects. -1 is all but top fifth.')
    print(z.query("width==.1 and mark=='H' and comparator=='remaining' and local=='ac20'")[
        ['gene_rank','match','which','top_n','other_n','top_neff','other_neff','signal_gap','high_ac20','low_ac20','adult','adult_lo','adult_hi']].round(4).to_string(index=False))
    print(z.query("width==.1 and mark=='H' and match=='weighted' and which=='top_minus_other'")[
        ['local','gene_rank','comparator','top_n','other_n','mass','high_ac20','low_ac20','adult','adult_lo','adult_hi']].round(4).to_string(index=False))

if __name__=='__main__':
    run()
