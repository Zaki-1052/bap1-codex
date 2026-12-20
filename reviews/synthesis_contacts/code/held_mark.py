# reviews/synthesis_contacts/code/held_mark.py
"""Does switching the reference explain the H3K27me3 contrast? Hold out entire dates."""
import numpy as np
import pandas as pd
import h5py
from anchors import OUT, W, AUTO
from mark_comparison import memberships


def main():
    g=pd.read_table(OUT/'data/grid.tsv.gz')
    m=pd.read_table(OUT/'results/marks_by_library.tsv').query('mask=="complete" and assay=="me3"')
    assert len(m)==16 and m.track.is_unique
    values=pd.DataFrame(index=g.index[g.valid])
    for track in m.track:
        v=np.zeros(len(g))
        with h5py.File(W/'retained/signal'/(track+'.h5'),'r') as f:
            for c in AUTO:
                q=g[g.chrom.eq(c)&g.valid]
                v[q.index]=f[c][:][q.start.to_numpy()[:,None]//50+np.arange(500)].mean(axis=1,dtype='float64')
        values[track]=v[g.valid.to_numpy()]
    rows=[]; held=[]
    for age,d in m.groupby('stage'):
        top,other=memberships(g,age)
        ref=values[d[d.condition=='ctrl'].track].rank(axis=0,pct=True,ascending=False).mean(axis=1)
        assert np.array_equal(ref.rank(pct=True,method='first')*100<=.5,top[g.valid])
        for date,sub in d.groupby('batch'):
            selecting=d.loc[(d.condition=='ctrl')&~d.batch.eq(date),'track']
            q=values[selecting].rank(axis=0,pct=True,ascending=False).mean(axis=1).rank(pct=True,method='first')*100
            a=q<=.5; b=(q>2.5)&(q<=12)
            overlap=int((a & top[g.valid]).sum())
            assert a.sum()==430 and b.sum()==8179
            for mask,valid in [('complete',g.valid[g.valid]),('no_Hox',~g.hox[g.valid])]:
                high=values.loc[a&valid,sub.track].mean(axis=0)
                low=values.loc[b&valid,sub.track].mean(axis=0)
                val=np.log2(high/low)
                for row in sub.itertuples():
                    held.append(dict(stage=age,held_date=date,mask=mask,condition=row.condition,
                                     track=row.track,n_top=(a&valid).sum(),n_other=(b&valid).sum(),
                                     top=high[row.track],other=low[row.track],log_ratio=val[row.track]))
                ctrl=val[sub[sub.condition=='ctrl'].track].mean()
                mut=val[sub[sub.condition=='mut'].track].mean()
                rows.append(dict(stage=age,held_date=date,mask=mask,n_select=len(selecting),n_ctrl=len(sub)//2,
                                 top_overlap=overlap,ctrl=ctrl,mut=mut,delta=mut-ctrl))
    tab=pd.DataFrame(rows)
    tab.to_csv(OUT/'results/held_mark.tsv',sep='\t',index=False)
    pd.DataFrame(held).to_csv(OUT/'results/held_mark_by_library.tsv',sep='\t',index=False)
    print(tab.round(4).to_string(index=False))
    print('Equal-date means',tab.groupby(['stage','mask']).delta.mean())
    for key,t in tab.groupby(['stage','mask']):
        print(key,'mean weighted by libraries',round(np.average(t.delta,weights=t.n_ctrl),4))


if __name__=='__main__':
    main()
