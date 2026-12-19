# investigations/nanopore/context_checks.py
"""Breadth of the reserved-chromosome sign change across 8-base contexts and alternate TET references."""
from time import monotonic
import numpy as np
import pandas as pd
from data import TAB,write,read,verify,profiles,SEQ,W
from design import MICE,predictor,measurements
from regions import SPLITS
import tails


def references(profile):
    words,reverse,_,_=profile
    p=predictor(profile,np.arange(4096),'strand')
    outer=pd.DataFrame(dict(word=words,motif=[min(s[2:6],r[2:6]) for s,r in zip(words,words[reverse])],
                            dA=p[:,0],combined=p[:,2],first=p[:,4]))
    manifest=read(SEQ/'public_tables.tsv')
    file=manifest.loc[(manifest.article=='PMC8786823')&manifest.name.str.contains('MOESM4'),'name'].item()
    path=verify(W/'downloads/sequence'/file,SEQ/'public_tables.tsv')
    raw=pd.read_excel(path,sheet_name='Tabelle1',skiprows=4,header=None,usecols=[0,1,3])
    raw.columns=['word','TET1','TET2']
    raw.index=raw.pop('word').str.replace(' ','')
    a=raw.loc[[s[1:7] for s in words]].to_numpy()
    combined=np.log((a/a.mean(0)).mean(1))
    combined=(combined-combined.mean())/combined.std()
    np.testing.assert_allclose(outer.combined,combined-combined[reverse],atol=1.e-10)
    for k,v in zip(raw.columns,np.log(a).T):
        outer[k]=(v-v[reverse])/v.std()
    return outer


def aggregate(d,observed,reference,key,table):
    """Limit to common cells before summing over 10-point chemistry bins for each exact 8-mer."""
    gain=d['groups']['gain',key]
    loss=d['groups']['loss',key]
    take=(d['chrom']>=5)&(gain|loss)
    i=np.flatnonzero(take)
    words=d['words'][i].astype('i4')
    ref=(reference[i][:,:,[0,2]].mean(axis=1))
    decile=np.clip(np.floor(np.round(ref*10,10)).astype('i4'),0,9)
    index=(((words*10+decile[:,0])*10+decile[:,1])*2+loss[i])
    size=4096*10*10*2
    counts=np.bincount(index,minlength=size).reshape(4096,10,10,2)
    w=counts.min(axis=3)
    corr=np.column_stack([w.ravel(),w.ravel()]).reshape(counts.shape)
    factor=np.divide(corr,counts,where=counts>0,out=np.zeros_like(counts,dtype=float)).ravel()[index]
    orient=np.sign(table.dA.to_numpy()[words])
    delta=100.*(observed[i,0,:]-observed[i,1,:])*orient[:,None]
    arm=loss[i].astype('i4')
    result=table.copy()
    result['matched']=w.sum(axis=(1,2))
    for j,label in enumerate(['gain','loss']):
        ix=(arm==j)&(factor>0)
        den=np.bincount(words[ix],weights=factor[ix],minlength=4096)
        np.testing.assert_allclose(den,result.matched,atol=1.e-7)
        result['n_'+label]=np.bincount(words[ix],minlength=4096)
        for k,name in [(0,'T'),(1,'M'),(2,'H'),(5,'fail')]:
            num=np.bincount(words[ix],weights=factor[ix]*delta[ix,k],minlength=4096)
            result[label+'_'+name]=np.divide(num,den,out=np.full_like(num,np.nan),where=den>0)
    return result[result.matched>0].copy()


def summary(t):
    n=t.matched.to_numpy()
    g=t.gain_T.to_numpy()
    l=t.loss_T.to_numpy()
    delta=g-l
    info=dict(words=len(t),weight=int(n.sum()),gain_in=int(t.n_gain.sum()),loss_in=int(t.n_loss.sum()))
    for name,flag in [('reversal',(g>0)&(l<0)),('opposite',(g<0)&(l>0)),('above',(g>0)&(l>0)),
                     ('below',(g<0)&(l<0)),('same_or_both_zero',(g==0)|(l==0)),('higher_gain',delta>0)]:
        info[name]=int(flag.sum())
        info[name+'_weight']=int(n[flag].sum())
    assert sum(info[k] for k in ['reversal','opposite','above','below','same_or_both_zero'])==len(t)
    for name,value in [('gain',g),('loss',l),('difference',delta)]:
        info[name]=np.average(value,weights=n)
        info[name+'_median']=np.median(value)
    return info


def main():
    d=tails.get()
    start=monotonic()
    profile=profiles()
    reference=references(profile)
    obs=[measurements(d['mouse'][:,j]) for j in [0,1]]
    results=[]
    breadth=[]
    exclusions=[]
    original=read(TAB/'balance_direct.tsv',dtype={'split':str})
    for i,sample in enumerate(MICE):
        for key in SPLITS:
            frame=aggregate(d,obs[i],obs[1-i],key,reference)
            results.append(frame.assign(sample=sample,split=key))
            for assay in ['combined','TET1','TET2','first']:
                for unit,sign in [('both',1),('opposed',-1)]:
                    eligible=frame[(abs(frame.dA)>=1)&(np.sign(frame.dA)*sign*frame[assay]>=.5)]
                    for minimum in [1,20]:
                        take=eligible[eligible.matched>=minimum]
                        desc=summary(take)
                        breadth.append(dict(sample=sample,split=key,profile=assay,subset=unit,minimum=minimum,**desc))
                        if assay=='combined' and minimum==1:
                            prior=original[original['sample'].eq(sample)&(original.split==key)&
                                           original.method.eq('other10')&original.subset.eq(unit)].set_index('arm')
                            np.testing.assert_allclose([desc['gain'],desc['loss']],prior.loc[['gain','loss'],'T_gap'],atol=1.e-8)
                            assert desc['words']==prior.motifs.iloc[0]
                            for motif in sorted(eligible.motif.unique()):
                                v=summary(eligible[eligible.motif!=motif])
                                exclusions.append(dict(sample=sample,split=key,subset=unit,excluded=motif,**v))
            print(sample,key,'seconds',round(monotonic()-start,1),flush=True)
    write(pd.concat(results,ignore_index=True),TAB/'context_matches.tsv.gz',float_format='%.10g')
    z=pd.DataFrame(breadth)
    write(z,TAB/'context_support.tsv',float_format='%.10g')
    e=pd.DataFrame(exclusions)
    write(e,TAB/'context_exclusions.tsv',float_format='%.10g')
    z['pc_reversal']=100*z.reversal_weight/z.weight
    z['pc_higher_gain']=100*z.higher_gain_weight/z.weight
    print(z.groupby(['profile','subset','minimum'])[['words','weight','reversal','pc_reversal','higher_gain',
                 'pc_higher_gain','gain','loss','difference']].mean().round(3).to_string())
    print(e.groupby(['subset','excluded'])[['words','weight','gain','loss','difference']].mean().round(3).to_string())


if __name__=='__main__':main()
