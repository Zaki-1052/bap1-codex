# investigations/evoc_strands/weighted.py
"""Separate an amount effect and a composition effect on the same weighted CpGs.

Each site receives weight T0F*T0O*T1F*T1O. The control/perturbation
comparison can also be a within-genotype age comparison. At depth >=2
remove self-products of calls within one sample and strand. A second
calculation uses independent EM protection as the extra total observation.
"""
from observed import *
from partition import oriented,support
from scipy.stats import multinomial

PAIRINGS={'adult':(2,3),'P12':(0,1),'normal':(0,2),'mut_age':(1,3)}
ALGS=['independent_reads','raw','EM']
# Order of columns in the input is T, M, H, modified with no type.


def pieces(z,n,mode,em=None):
    """Return four-weight numerator and its two additive components per strand."""
    if n.min()<2 or not np.isfinite(z).all():raise ValueError('Need finite observed values at depth two')
    t=z[:,:,:,0]
    chemical=z[:,:,:,1:]
    assert np.allclose(t,chemical.sum(3)) and t.shape==(len(n),2,2)
    if mode=='raw':
        second=t*t
        joint=t[:,:,:,None]*chemical
    elif mode=='independent_reads':
        corrected=(n*t-1)/(n-1)
        second=t*corrected
        joint=chemical*corrected[...,None]
        assert second.min()>-1.e-10 and joint.min()>-1.e-10
    elif mode=='EM':
        assert em is not None and em.min()>=0 and em.max()<=1
        second=t*em
        joint=chemical*em[...,None]
    else:raise ValueError(mode)
    np.testing.assert_allclose(joint.sum(-1),second,atol=1.e-12)
    other=(t[:,0]*t[:,1])[:,::-1]
    weight=t.prod((1,2))
    def diffprod(a,b):return a[:,1]*b[:,0]-a[:,0]*b[:,1]
    # One factor of T from each of the two samples. H1*H0 is never used.
    total=other*diffprod(second,t)
    measured=other[...,None]*diffprod(joint,t[...,None])
    balance=other[...,None]*diffprod(chemical,second[...,None])
    change_ratio=other[...,None]*diffprod(chemical,t[...,None])
    amount=.5*(measured-balance)
    share=.5*(measured+balance)
    np.testing.assert_allclose(total,measured.sum(-1),atol=1.e-11)
    np.testing.assert_allclose(share.sum(-1),0.,atol=1.e-11)
    np.testing.assert_allclose(amount.sum(-1),total,atol=1.e-11)
    np.testing.assert_allclose(share+amount,measured,atol=1.e-11)
    if mode=='EM':
        # The extra EM observation estimates a second measurement of T,
        # so the uncorrected identity is about EM, scaled by evoC composition.
        np.testing.assert_allclose(total,(em[:,1]-em[:,0])*weight[:,None],atol=1.e-11)
    values={'T':total}
    for i,tag in enumerate(['M','H','untyped']):
        values[tag]=measured[...,i]
        values[tag+'_share']=change_ratio[...,i]
        values[tag+'_from_T']=amount[...,i]
        values[tag+'_from_share']=share[...,i]
    return weight,values


def benchmark():
    # Check the exact expectation under multinomial sampling at finite depth,
    # including zero assigned calls, then check noiseless splits of arbitrary states.
    rng=np.random.default_rng(233415)
    for total in [2,3,8]:
        n=total
        indices=[(m,h,b,n-m-h-b) for m in range(n+1) for h in range(n-m+1) for b in range(n-m-h+1)]
        counts=np.array(indices)
        prob=rng.dirichlet(np.ones(4))
        dist=multinomial.pmf(counts,n,prob)
        y=counts[:,:3]/n
        m0=(y.sum(1)*n-1)/(n-1)
        target=prob[:3]*prob[:3].sum()
        np.testing.assert_allclose((dist*m0)@y,target,atol=1.e-12)
        np.testing.assert_allclose(dist@(m0*y.sum(1)),prob[:3].sum()**2,atol=1.e-12)
    cells=rng.dirichlet(np.ones(4),size=(300,2,2))[:,:,:,:3]
    t=cells.sum(-1)
    z=np.concatenate([t[...,None],cells],axis=-1)
    w,res=pieces(z,np.full_like(t,2),'raw')
    for j,c in enumerate(['M','H','untyped']):
        r=cells[...,j]/t
        np.testing.assert_allclose(res[c+'_from_T'],(t[:,1]-t[:,0])*r.mean(1)*w[:,None],atol=1.e-11)
        np.testing.assert_allclose(res[c+'_from_share'],(r[:,1]-r[:,0])*t.mean(1)*w[:,None],atol=1.e-11)
    print('Verified finite-sample factorial moment expectation and all direct decompositions.',flush=True)


def run():
    benchmark()
    d,lib,v,n,p,cn=harmonized()
    chrom=d.chrom.str[3:].astype(int).values
    x=matrix(d);selection=masks(x)
    by=defaultdict(dict);labels={};sizes=[];each=[]
    for split,sex,ids in assignments(lib):
        regions=raw_sets(d,split)
        for rule,mindepth in [('all2',n.min((1,2))),('all3',n.min((1,2))),('joint2',np.minimum(n.min((1,2)),cn.min((1,2))))]:
            for group in GROUPS:
                if rule!='all2' and group not in ['gain',CASE,COMPARE]:continue
                for method in ['strong','aligned','opposed','all','strong_TET']:
                    if group!='gain' and method not in ['strong','all']:continue
                    if rule!='all2' and method!='strong':continue
                    flag,direction=selection[method]
                    idx=np.flatnonzero(flag&regions[group]&(mindepth>=int(rule[-1])))
                    if len(idx)<100:continue
                    sign=(direction[idx]<0).astype(int)
                    values=order(v[idx][:,ids],sign)/100
                    depth=order(n[idx][:,ids],sign)
                    if rule=='joint2':alt=order(p[idx][:,ids[2:]-8],sign)/100
                    for mode in ALGS:
                        if mode=='EM' and rule!='joint2':continue
                        if mode=='raw' and rule!='all2':continue
                        meta=dict(group=group,rule=rule,method=method,mode=mode)
                        info=dict(**meta,screen=split,sex=sex)
                        tags=[];arrays=[];low=False
                        for label,pair in PAIRINGS.items():
                            if (mode=='EM' or rule!='all2' or group!='gain') and label!='adult':continue
                            w,q=pieces(values[:,pair],depth[:,pair],mode,alt if mode=='EM' else None)
                            diag=support(chrom[idx],w)
                            sizes.append(dict(**info,effect=label,**diag))
                            if diag['smallest_effective']<30:low=True
                            den=omission(chrom[idx],w)
                            z=100*oriented(omission(chrom[idx],np.stack(list(q.values()),axis=1))/den[:,None,None])
                            arrays.append(z)
                            tags.extend([(label,k) for k in q])
                        groupkey=(rule,mode,len(tags))
                        labels.setdefault(groupkey,tags)
                        assert labels[groupkey]==tags
                        if low:continue
                        val=np.concatenate(arrays,axis=1)
                        for j,(label,what) in enumerate(tags):
                            each.append(dict(**info,effect=label,quantity=what,**dict(zip(SIDES,val[0,j]))))
                        by[group,groupkey,method][split,sex]=val
        print('tested',split,sex,len(each),flush=True)
    out=[]
    for (group,(rule,mode,num),method),(label,what),values in table(by,labels):
        for i,side in enumerate(SIDES):
            out.append(dict(group=group,rule=rule,method=method,mode=mode,effect=label,
                     quantity=what,side=side,**{k:v[i] for k,v in values.items()}))
    frame=pd.DataFrame(out)
    write(frame,OUTPUT/'weighted.tsv.gz',float_format='%.12g')
    write(pd.DataFrame(each),OUTPUT/'weighted_screens.tsv.gz',float_format='%.12g')
    write(pd.DataFrame(sizes),OUTPUT/'weighted_support.tsv.gz',float_format='%.12g')
    print(frame.query("group=='gain' and method=='strong' and side=='gap' and effect=='adult'").pivot(
          index=['rule','mode'],columns='quantity',values='value').round(3).to_string())
    print(frame.query("group in ['gain','gain_KR','gain_Aclow'] and method=='strong' and side=='gap' "
          "and rule=='all2' and effect=='adult' and mode=='independent_reads'").round(4).to_string(index=False))


if __name__=='__main__':run()
