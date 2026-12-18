# investigations/valleys/contribution.py
"""Contribution of the control developmental classes and overlap frequencies for the two RING1B groups."""
from fate import *


def interval(values,log=False):
    y=np.log(values) if log else values
    if not np.isfinite(y).all():raise ValueError('invalid jackknife statistic')
    span=student.ppf(.975,18)*np.sqrt(18/19*((y[1:]-y[1:].mean())**2).sum())
    p=np.array([y[0],y[0]-span,y[0]+span])
    return np.exp(p) if log else p


def count(chrom,x):
    y=np.bincount(chrom,weights=x,minlength=19)
    return np.r_[y.sum(),y.sum()-y]


def test(x,g,lab,names,cut,early,late,labels,d):
    # Exclusive RING1B peak populations across the two classes of interest.
    assert (x.panel=='ring').all()
    code=pd.Categorical(x.chrom,categories=AUTO).codes
    affected=x.ring_direction.eq('gain').to_numpy()
    below=x.ring_direction.eq('other').to_numpy()
    totals={}
    values=[]
    y=lab[:,names.index('core_total_adult')]
    z=lab[:,names.index('core_total_normal')]
    initial=lab[:,names.index('core_total_P12')]
    for group,mask in [('R_gain',affected),('R_below',below)]:
        ns=count(code,mask)
        allsum=count(code,y*mask)
        assert np.all(ns>0)
        primary=[]
        for tag in ['early_only','retained_part','no_remnant','outside','both','adult_only']:
            sel=mask&g[tag]
            head=dict(cut=cut,early=early,late=late,group=group,state=tag)
            a=count(code,sel)
            ed=count(code,y*sel)
            totals[group,tag]=dict(rate=a/ns,mean_weight=ed/ns,
                  neg_rate=count(code,sel&(y< -5))/np.maximum(a,1))
            if group=='R_gain':totals[group,tag]['share']=ed/allsum
            if tag not in ['retained_part','no_remnant']:
                primary.append(ed)
            loc=d.iloc[np.flatnonzero(sel)]
            values.append(dict(**head,n=int(a[0]),n_total=int(ns[0]),sum_effect=ed[0],
                         sum_all=allsum[0],higher5=int(np.sum(sel&(y>5))),lower5=int(np.sum(sel&(y< -5))),
                         normal_up5=int(np.sum(sel&(z>5))),normal_down5=int(np.sum(sel&(z< -5))),
                         already_lower5=int(np.sum(sel&(initial< -5))),
                         H2AK119ub_gain=int(np.sum(sel&x.ub_direction.eq('gain').values)),
                         early_ac=int(np.sum(sel&x.young_ac.values)),adult_ac=int(np.sum(sel&x.ctrl_ac.values)),
                         hit_Li_hypo=int(loc.P39_cKO_hypo_401.sum()),hit_Li_dev=int(loc.P0_to_P39_up_401.sum()),
                         hit_Li_rev=int(loc.P0_to_P39_down_401.sum()),hit_Li_me3=int(loc.P39_me3_gain_401.sum())))
        np.testing.assert_allclose(sum(primary),allsum,atol=1.e-6)
    return values,totals


def main():
    x,m=load()
    d=read(TAB/'li_labels.tsv.gz')
    for k in ['panel','row','center']:np.testing.assert_array_equal(x[k],d[k])
    regs=pd.read_parquet(KEEP/'regions.parquet',use_threads=False)
    counts=[];intervals=[]
    for cut in CUTS:
        totals=[]
        for early,late in product([1,2],repeat=2):
            g,u,v=transition(x,regs,m,cut,early,late)
            arr,keys=split_values(x,early,late)
            sel=x.panel.eq('ring').to_numpy()
            cfg={k:z[sel] for k,z in g.items()}
            rows,info=test(x[sel],cfg,arr[sel],keys,cut,early,late,u[sel],d[sel])
            counts+=rows
            totals.append(info)
        for key in totals[0]:
            group,state=key
            for measure in totals[0][key]:
                val=np.stack([q[key][measure] for q in totals])
                point,lo,hi=interval(val.mean(0))
                intervals.append(dict(cut=cut,group=group,state=state,measure=measure,value=point,lo=lo,hi=hi,
                            split_low=val[:,0].min(),split_high=val[:,0].max()))
            if group=='R_gain':
                high=np.stack([q[key]['rate'] for q in totals]).mean(0)
                low=np.stack([q['R_below',state]['rate'] for q in totals]).mean(0)
                assert min(high)>0 and min(low)>0
                for name,metric in [('ratio',high/low),('difference',high-low)]:
                    p,l,h=interval(metric,log=name=='ratio')
                    intervals.append(dict(cut=cut,group='gain_vs_below',state=state,measure=name,value=p,lo=l,hi=h))
    y=pd.DataFrame(counts)
    out=pd.DataFrame(intervals)
    write(y,TAB/'early_frequency.tsv',float_format='%.9g')
    write(out,TAB/'early_intervals.tsv',float_format='%.9g')
    print(y.query("cut==30 and state=='early_only'").to_string(index=False))
    print(out.query("state=='early_only'").round(4).to_string(index=False))


if __name__=='__main__':main()
