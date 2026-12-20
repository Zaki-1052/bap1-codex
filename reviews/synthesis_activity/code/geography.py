# research/reviews/synthesis_activity/code/geography.py
"""Regional balance, laboratory control splits and sensitivity to normal age references."""
import numpy as np
import pandas as pd
from common import AGE,HIST,counts,per_million,labels,contrast,scaled,prior_weights,load,write,clean8,log_ratio
from history import measured


def grouped(v,g):
    return np.bincount(g,weights=v,minlength=g.max()+1)


def geography(x,m,w):
    rows=[]
    perlib=[]
    for target in ['Frank','Zhao']:
        a0,b0=w[target,'all_measured',-1,-1]
        zone=(a0+b0>0)&clean8(x)
        sites=x.loc[zone].reset_index(drop=True)
        a,b=scaled(a0[zone]),scaled(b0[zone])
        for size in [1000000,250000,100000,25000]:
            for shift in [0,size//2]:
                g=pd.factorize(pd.MultiIndex.from_arrays([sites.chrom,(sites.center+shift)//size]))[0]
                va,vb=grouped(a,g),grouped(b,g)
                common=np.minimum(va,vb)
                both=common[g]>0
                wa,wb=scaled(a*common[g]/np.where(va[g]>0,va[g],1.)), scaled(b*common[g]/np.where(vb[g]>0,vb[g],1.))
                tied=scaled(common)
                np.testing.assert_allclose(grouped(wa,g),tied)
                np.testing.assert_allclose(grouped(wb,g),tied)
                if min(1/(wa@wa),1/(wb@wb))<100:
                    raise ValueError((target,size,shift,'too little overlap'))
                for age in AGE:
                    for mark in ['ac','ub']:
                        mt=m[(m.age==age)&(m.mark==mark)].reset_index(drop=True)
                        mat=counts(sites,mt)
                        meta=dict(target=target,age=age,mark=mark,tile_bp=size,offset=shift,
                                  represented_weight_high=a[both].sum(),represented_weight_low=b[both].sum(),
                                  common_weight=common.sum(),tiles=int((common>0).sum()))
                        check=measured(mat,wa,wb,mt,meta)[0]
                        v=log_ratio(mat,wa,wb)
                        # Within an individual tile, H and L are weighted means. Their ratio
                        # to the sum cancels even a different multiplicative factor in each tile.
                        h=np.column_stack([grouped(y*wa,g) for y in mat.T])
                        l=np.column_stack([grouped(y*wb,g) for y in mat.T])
                        used=((h+l)>0).all(axis=1)&(tied>0)
                        cond=scaled(tied[used])@(h[used]/(h[used]+l[used]))
                        r=contrast(cond,mt)
                        check.update(dict(k_tiles=used.sum(),tile_retention=tied[used].sum(),
                                          tile_delta_pp=100*r['delta'],tile_lo_pp=100*r['lo'],tile_hi_pp=100*r['hi']))
                        rows.append(check)
                        for i,row in enumerate(mt.itertuples()):
                            perlib.append({**meta,'sample':row.sample,'genotype':row.genotype,
                                           'date':row.date,'log_ratio':v[i],'high_fraction':cond[i]})
    d=write(rows,'geography.tsv')
    write(perlib,'geography_libraries.tsv')
    print(d[(d.age=='adult')][['target','mark','tile_bp','offset','tiles','eff_high','eff_low',
                 'ctrl','mut','effect','hi_bound','gap_upper','k_tiles','tile_retention','tile_delta_pp',
                 'tile_lo_pp','tile_hi_pp']].round(4).to_string(index=False))


def split(x,m,w):
    out=[]
    for (target,model,c,h),(a,b) in w.items():
        if c<0:continue
        for (age,mark),s in m.groupby(['age','mark']):
            mt=s[labels(s)==1-c].reset_index(drop=True)
            for outer in [False,True]:
                meta=dict(target=target,model=model,c=c,h=h,age=age,mark=mark,zone='outer' if outer else 'center')
                n=counts(x,mt,outer)
                row=measured(n,a,b,mt,meta)[0]
                for name,j in [('high',a),('low',b)]:
                    v=np.log2(j@per_million(x,mt,outer))
                    group=mt.genotype.eq('ctrl').to_numpy()
                    row[name+'_ctrl_logcpm']=v[group].mean()
                    row[name+'_mut_logcpm']=v[~group].mean()
                    row[name+'_delta']=v[~group].mean()-v[group].mean()
                out.append(row)
    d=write(out,'held_controls.tsv')
    sub=d[(d.age=='adult')&(d.target=='Zhao')&(d.model=='study_both')]
    print(sub[['mark','zone','c','h','ctrl','mut','effect','gap_upper','high_delta','low_delta']].round(4).to_string(index=False))


def external(x,m):
    out=[]
    sites=x[x.panel.eq('lineage')].set_index('source_index')
    groups=pd.read_parquet(HIST/'history_repeated_weights.parquet')
    bal=pd.read_csv(HIST/'history_repeated_balance.tsv',sep='\t')
    for (target,model,p7,p60),g in groups.groupby(['target','model','rank_P7','rank_P60']):
        s=sites.loc[g.source_index]
        a=scaled(g.weight_high)
        b=scaled(g.weight_low)
        held=bal[(bal.target==target)&(bal.model==model)&(bal.rank_P7==p7)&(bal.rank_P60==p60)&(bal.mark=='held_Frank')]
        for age in AGE:
            mt=m[(m.age==age)&(m.mark=='ac')].reset_index(drop=True)
            meta=dict(target=target,model=model,age=age,p7=p7,p60=p60,held_Frank=held['diff'].item())
            out.append(measured(counts(s,mt),a,b,mt,meta)[0])
    d=write(out,'age_reference.tsv')
    print(d[(d.model=='all_measured')&(d.age=='adult')][['target','p7','p60','held_Frank','ctrl','mut','effect','hi_bound','gap_upper']].round(4).to_string(index=False))


if __name__=='__main__':
    x,m=load()
    w=dict(prior_weights(x))
    geography(x,m,w)
    split(x,m,w)
    external(x,m)
