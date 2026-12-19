# investigations/polycomb/code/conway_rates.py
"""Report denominators, arm distributions and responses of both signs for the ESC test."""
from conway_contrasts import *
from events import compare as rate_ratio

def estimate(phase):
    p=Panel(phase,50)
    regions=choose(p)
    records=[];rates=[];stability=[];flat=[]
    for scope in ['active_upper','active_all','intergenic_upper','intergenic_all','clean_all']:
        mask=regions[scope].to_numpy()
        idx=np.flatnonzero(mask)
        marker=p.change('EV','di')[idx]
        held=p.d.iloc[idx].reset_index(drop=True)
        for j in range(2):
            rank=marker[:,j]
            lo,hi=np.quantile(rank,[.25,.75])
            first=rank>=hi;second=rank<=lo
            if hi<=lo:raise ValueError((scope,j,'inseparable score thresholds'))
            common=first|second
            base=dict(selection=scope,split=j+1,total=len(idx),left=lo,right=hi,n_both=(first&second).sum())
            if phase=='all' and scope=='active_upper':
                flat.append(held.assign(split=j+1,score=rank,checked=marker[:,1-j],
                   upper=first,lower=second))
            for name,(a,b) in CONTRASTS.items():
                if not p.available(a,'tri') or not p.available(b,'tri'):continue
                for key in ['tri','ub','di']:
                    if not p.available(a,key) or not p.available(b,key):continue
                    for scale in ['cpm','rx']:
                        delta=p.change(name,key,scale=scale)[idx]
                        if key=='di' and name=='EV':delta=delta[:,[1-j]]
                        v=delta.mean(axis=1)
                        case=dict(**base,contrast=name,mark=key,scale=scale,n_pairs=delta.shape[1])
                        stability.append(dict(**case,rho=spearmanr(rank,v).statistic,pearson=np.corrcoef(rank,v)[0,1]))
                        pair_counts=p.counts(a,key)[idx]+p.counts(b,key)[idx]
                        if key=='di' and name=='EV':pair_counts=pair_counts[:,[1-j]]
                        upper_support=pair_counts.sum(axis=1)
                        events={'gain':v>0,'loss':v<0,'large_gain':v>1,'large_loss':v< -1}
                        if delta.shape[1]==2:
                            events['positive_both']=((delta>0)&(pair_counts>0)).all(axis=1)
                            events['negative_both']=((delta<0)&(pair_counts>0)).all(axis=1)
                        events={k:flag&(upper_support>0) for k,flag in events.items()}
                        for group,use in [('higher_K36',first),('lower_K36',second)]:
                            row=dict(**case,group=group,n=use.sum(),zero_pairs=(upper_support[use]==0).sum(),
                              fewer_10=(upper_support[use]<10).sum(),n_zeros=((v[use]==0)&(upper_support[use]>0)).sum(),mean=v[use].mean(),
                              median=np.median(v[use]),q10=np.quantile(v[use],.1),q90=np.quantile(v[use],.9))
                            records.append({**row,**{k:q[use].sum() for k,q in events.items()}})
                        if key!='tri':continue
                        for endpoint,flags in events.items():
                            row=rate_ratio(held[common],first[common],flags[common],endpoint,scope)
                            if min(row['events_case'],row['events_other'])==0:row['rr_lo']=row['rr_hi']=np.nan
                            rates.append({**case,**row})
    for k,t in [('rates',rates),('distributions',records),('association',stability)]:
        write(pd.DataFrame(t),TAB/f'conway_{phase}_{k}.tsv')
    if flat:write(pd.concat(flat,ignore_index=True),TAB/'conway_ordering.tsv.gz')
    z=pd.DataFrame(records)
    print(z[z.selection.eq('active_upper')&z.mark.eq('tri')&z.scale.eq('rx')][['split','contrast','group','n','fewer_10','mean','median','gain','loss','large_gain','large_loss']].round(3).to_string(index=False))

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('phase',choices=['first','rescue','all'])
    estimate(ap.parse_args().phase)
