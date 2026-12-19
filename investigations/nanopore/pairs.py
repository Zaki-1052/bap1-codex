# investigations/nanopore/pairs.py
"""Direct high/low comparisons within tiles or across the two strands of a dyad."""
from time import monotonic
import argparse
from data import np,pd,AUTO,TAB,profiles,write,read,LABELS
from design import (read_chrom,sites,measurements,safe_ratio,predictor,MICE,MAIN,CHANNELS)
from regions import SETS,SPLITS
from summarize import interval

FEATURES=['TM','A','E1','shifted_TM']
COMPARE=['T','M','H','valid','failed','no_call','different','deleted','min_H','max_H']
COLS=[CHANNELS.index(x) for x in COMPARE]
COUNT=['base_tiles','base_dyads','tiles','pairs','high_n','low_n','H_greater','H_equal','H_less',
       'T_greater','T_equal','T_less','both_Tpos','both_zero']
ADDED=['weight','dx','shared_weight','share_high','share_low','composition','amount']
NUM=COUNT+ADDED+[f'{k}_{side}' for side in ['high','low'] for k in COMPARE]


def grouped(g):
    assert len(g)>0 and np.all(g[1:]>=g[:-1])
    first=np.r_[0,np.flatnonzero(g[1:]!=g[:-1])+1]
    n=np.diff(np.r_[first,len(g)])
    return first,n


def dyad(x,y,g):
    """Within each tile compare high and low groups of distinct dyads. A unit is one eligible tile."""
    first,n=grouped(g)
    high=x>=.5
    low=x<=-.5
    nh=np.add.reduceat(high,first,dtype='i4')
    nl=np.add.reduceat(low,first,dtype='i4')
    ok=(nh>0)&(nl>0)
    if not ok.any():return
    avg=y.mean(axis=1)
    joint=np.column_stack([x,avg])
    def group_mean(mask,den):
        return np.add.reduceat(joint*mask[:,None],first,axis=0)[ok]/den[ok,None]
    a=group_mean(high,nh)
    b=group_mean(low,nl)
    assert np.all(a[:,0]-b[:,0]>=1-1.e-10)
    return a[:,1:],b[:,1:],a[:,0]-b[:,0],np.ones(len(a)),len(a),nh[ok].sum(),nl[ok].sum()


def strand(x,y,g):
    """At each dyad index with at least one oriented SD of score difference, compare the two marginal rates."""
    large=np.abs(x)>=1
    if not large.any():return
    first,n=grouped(g[large])
    row=np.flatnonzero(large)
    flip=(x[large]<0).astype('i4')
    return y[row,flip],y[row,1-flip],np.abs(x[large]),np.repeat(1./n,n),len(first),len(row),len(row)


def summarize_pair(pair,g):
    a,b,dx,w,ntiles,nhi,nlo=pair
    assert abs(w.sum()-ntiles)<1.e-6 and len(a)==len(b)
    ta,tb=a[:,0],b[:,0]
    ha,hb=a[:,2],b[:,2]
    valid=(ta>0)&(tb>0)
    empty=(ta==0)&(tb==0)
    s=safe_ratio(ha+hb,ta+tb)
    amount=(ta-tb)*s
    comp=ha-hb-amount
    delta=safe_ratio(2*ta*tb,ta+tb)*(safe_ratio(ha,ta)-safe_ratio(hb,tb))
    np.testing.assert_allclose(delta,comp,atol=1e-12)
    sizes=[1+np.count_nonzero(np.diff(g)),len(g),ntiles,len(a),nhi,nlo]
    for d in [ha-hb,ta-tb]:
        sizes+=[np.sum(d>1.e-12),np.sum(np.abs(d)<=1.e-12),np.sum(d< -1.e-12)]
    sizes+=[valid.sum(),empty.sum()]
    assert sum(sizes[6:9])==sum(sizes[9:12])==len(a)
    totals=[w.sum(),w@dx,w[valid].sum(),w[valid]@(ha[valid]/ta[valid]),
            w[valid]@(hb[valid]/tb[valid]),w@comp,w@amount]
    z=np.r_[sizes,totals,w@a,w@b]
    assert len(z)==len(NUM) and np.isfinite(z).all()
    return dict(zip(NUM,z))


def raw_sums():
    prof=profiles()
    rows=[]
    for c in AUTO:
        start=monotonic()
        d=read_chrom(c)
        mask=sites(d,d['minimum']>=5)
        for group,key in SETS:
            if group not in MAIN:continue
            idx=np.flatnonzero(mask&d['groups'][group,key][d['region']])
            if not len(idx):continue
            g=d['region'][idx]
            for j,mouse in enumerate(MICE):
                y=measurements(d['mouse'][idx,j])[:,:,COLS]
                for kind,func in [('dyad',dyad),('strand',strand)]:
                    score=predictor(prof,d['words'][idx],kind)
                    negative=predictor(prof,d['shift'][idx],kind)[:,2]
                    for feature in FEATURES:
                        x=negative if feature=='shifted_TM' else score[:,LABELS.index(feature)]
                        pair=func(x,y,g)
                        if pair is None:continue
                        row=summarize_pair(pair,g)
                        rows.append(dict(chrom=c,group=group,split=key,sample=mouse,kind=kind,feature=feature,**row))
        print(c,'rows',len(rows),'seconds',round(monotonic()-start,1),flush=True)
        del d
    out=pd.DataFrame(rows)
    write(out,TAB/'pairs_chrom.tsv.gz')


def outcomes(a):
    v={k:a[...,i] for i,k in enumerate(NUM)}
    n=v['weight']
    assert np.min(n)>0 and np.min(v['shared_weight'])>0
    vals={k:100*v[k]/v['pairs'] for k in COUNT[6:]}
    vals['dx']=v['dx']/n
    for field in COMPARE:
        for side in ['high','low']:
            scale=1. if field=='valid' else 100.
            tag=field+'_'+side
            vals[tag]=scale*v[tag]/n
        vals[field+'_gap']=vals[field+'_high']-vals[field+'_low']
    vals['H_adverse_min']=vals['min_H_high']-vals['max_H_low']
    vals['H_adverse_max']=vals['max_H_high']-vals['min_H_low']
    for side in ['high','low']:
        vals['mass_'+side]=100*v['H_'+side]/v['T_'+side]
        vals['positive_'+side]=100*v['share_'+side]/v['shared_weight']
    for estimand in ['mass','positive']:
        vals[estimand+'_gap']=vals[estimand+'_high']-vals[estimand+'_low']
    for metric in ['amount','composition']:vals[metric]=100*v[metric]/n
    np.testing.assert_allclose(vals['H_gap'],vals['amount']+vals['composition'],atol=1.e-9)
    return list(vals),np.stack(list(vals.values()),axis=-1)


def summarize():
    d=read(TAB/'pairs_chrom.tsv.gz',dtype={'split':str})
    out=[]
    nrows=[]
    for (kind,group,feature),part in d.groupby(['kind','group','feature']):
        labels=sorted(part.split.unique())
        assert labels in [['00'],SPLITS]
        estimates=[]
        for sample in MICE:
            frame=part[part['sample'].eq(sample)].set_index(['split','chrom'])
            ix=pd.MultiIndex.from_product([labels,AUTO])
            a=frame[NUM].reindex(ix,fill_value=0).to_numpy().reshape(len(labels),19,-1)
            full=a.sum(axis=1,keepdims=True)
            sizes=full[:,0,:len(COUNT)].astype('i8')
            for label,count in zip(labels,sizes):
                nrows.append(dict(kind=kind,group=group,feature=feature,sample=sample,split=label,**dict(zip(COUNT,count))))
            names,val=outcomes(np.concatenate([full,full-a],axis=1))
            estimates.append(val)
        for sample,z in zip([*MICE,'mice'],[*estimates,np.mean(estimates,axis=0)]):
            summary=interval(z)
            for j,name in enumerate(names):
                out.append(dict(kind=kind,group=group,feature=feature,sample=sample,metric=name,
                                **{k:v[j] for k,v in summary.items()}))
    all_rows=pd.DataFrame(out)
    write(all_rows,TAB/'pairs.tsv.gz',float_format='%.10g')
    write(pd.DataFrame(nrows),TAB/'pair_counts.tsv')
    q=all_rows[(all_rows.feature=='TM')&all_rows['sample'].eq('mice')]
    print(q.pivot(index=['kind','group'],columns='metric',values='value').round(3).to_string())


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('action',choices=['all','summary'])
    if parser.parse_args().action=='all':raw_sums()
    summarize()
