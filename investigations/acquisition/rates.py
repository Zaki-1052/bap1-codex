# investigations/acquisition/rates.py
"""Directional frequencies and ratio intervals at the same chromatin-selected tiles."""
from trajectory import *

SPECS=[('gain20','both','neither','adult_down5'),('gain20','k4_alone','neither','adult_down5'),
       ('gain20','ring_alone','neither','adult_down5'),('gain20','both','k4_alone','adult_down5'),
       ('loss20','ac_loss','ac','adult_up5'),('gain20','ac_loss','ac','adult_up5')]


def summaries():
    data=read(TAB/'reach_chrom.tsv.gz')
    sets={k:h for k,h in data.groupby(['group','model','signal'])}
    rows=[];summary=[]
    for group,query,reference,event in SPECS:
        for mode in data.model.unique():
            g1=(group,mode,query)
            g2=(group,mode,reference)
            if g1 not in sets or g2 not in sets:continue
            tag=dict(group=group,model=mode,signal=query,reference=reference,event=event)
            pairs=[]
            for e,a in FOLDS:
                scores=[];totals=[]
                for key in (g1,g2):
                    d=sets[key]
                    z=d[(d.early==e)&(d.late==a)].set_index('chrom').reindex(AUTO,fill_value=0)
                    counts=jack_sum(z[[event,'tiles']].values)
                    assert np.max(counts[:,0]-counts[:,1])<=0
                    if counts.min()<=0:break
                    scores.append(counts[:,0]/counts[:,1])
                    totals.extend(counts[0])
                if len(scores)<2:continue
                r1,r2=scores
                pairs.append(np.stack([r1,r2,r1-r2]))
                rows.append(dict(**tag,early=e,late=a,case=totals[0],n_case=totals[1],control=totals[2],n_control=totals[3],
                     rate_case=r1[0],rate_control=r2[0],difference=r1[0]-r2[0],relative=r1[0]/r2[0]))
            if len(pairs)!=4:continue
            arms=np.stack(pairs).mean(0)
            c,l,r=arms
            log=np.log(c/l)
            lo,hi=margins(log)
            a,b=margins(r)
            summary.append(dict(**tag,case_fraction=c[0],comparison_fraction=l[0],delta=r[0],delta_lo=a,delta_hi=b,
                               RR=c[0]/l[0],RR_lo=np.exp(lo),RR_hi=np.exp(hi)))
    write(pd.DataFrame(rows),TAB/'rates_splits.tsv',float_format='%.10g')
    t=pd.DataFrame(summary)
    write(t,TAB/'rates.tsv',float_format='%.10g')
    print(t.query("model=='main'").round(4).to_string(index=False))


if __name__=='__main__':summaries()
