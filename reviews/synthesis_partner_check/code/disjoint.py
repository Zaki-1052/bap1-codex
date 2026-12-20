# reviews/synthesis_partner_check/code/disjoint.py
"""Sample one admissible triple per mutually disjoint gene pair and test coverage."""
from metrics import *

def choose(d,rng,n=128):
    # Draw directed gene pairs uniformly, then one triple uniformly within selected pairs.
    order=np.lexsort((d.partner,d.focal))
    a=d.focal.values[order]
    b=d.partner.values[order]
    edge=np.r_[0,np.nonzero((a[1:]!=a[:-1])|(b[1:]!=b[:-1]))[0]+1]
    count=np.diff(np.r_[edge,len(d)])
    out=[]
    for k in range(n):
        priority=rng.permutation(edge+rng.integers(count))
        used=set()
        rows=[]
        for j in priority:
            if a[j] in used or b[j] in used: continue
            rows.append(j)
            used.update([a[j],b[j]])
        take=order[rows]
        assert len(set(d.focal.values[take])|set(d.partner.values[take]))==2*len(take)
        out.append(take)
    return out

def getstats(z):
    # z has a single occurrence of each bin and gene-pair assignment.
    # Each chemical contrast by age assignment is ranked separately.
    anchor=z[:,0]
    same=z[:,1,:,::-1]
    other=z[:,2,:,::-1]
    x=rankdata(anchor,axis=0);u=rankdata(same,axis=0);v=rankdata(other,axis=0)
    x-=x.mean(axis=0);u-=u.mean(axis=0);v-=v.mean(axis=0)
    rho_xu=(x*u).mean(axis=0)/(x.std(axis=0)*u.std(axis=0))
    rho_xv=(x*v).mean(axis=0)/(x.std(axis=0)*v.std(axis=0))
    score=.5+.5*np.sign(abs(anchor-other)-abs(anchor-same))
    return np.stack([rho_xu.mean(axis=1),rho_xv.mean(axis=1),(rho_xu-rho_xv).mean(axis=1),
                     score.mean(axis=(0,2))],axis=1)

def conditions(d):
    s,a=side(d)
    ss,aa=side(d,age='adult')
    c=d.min_cg.ge(25).to_numpy()
    b=d.max_cg.le(d.min_cg*2).to_numpy()
    depth=d.min_dep.ge(200).to_numpy()
    m=d.min_modified.ge(20).to_numpy()
    ok=d.inside15.to_numpy()
    allf=np.ones(len(s),bool)
    for name,mask in [('all',allf),('same',s>a),('other',a>s),('same_1.5',s>1.5*a),('other_1.5',a>1.5*s),
                ('other_2',a>2*s),('other_repeat',(a>s)&(aa>ss)),('same_repeat',(s>a)&(ss>aa))]:
        yield name,'plain',mask
        yield name,'inside15',mask&ok
        if name in ['other_2','other_repeat','same_repeat']:continue
        for tag,adj in [('min25',c),('equal_sites',b),('coverage',depth),('min20pct',m),('combined',b&c&depth&m&ok)]:
            yield name,tag,mask&adj

def repeated():
    d,v=setup('grid')
    rng=np.random.default_rng(84127)
    results=[];first=[];summary=[];base=[]
    for group,label,use in conditions(d):
        x=d[use].reset_index(drop=True)
        q=v[use]
        if x.empty:
            raise ValueError(group,label)
        w=frequency(x.focal.values)
        desc=dict(group=group,condition=label,n=len(x),focal=x.focal.nunique(),others=x.partner.nunique(),
            edges=x.groupby(['focal','partner']).ngroups,centers=x.groupby(['chrom','center']).ngroups,
            mean_kb=5*np.average(x.steps,weights=w))
        vals={key:averaged(q,w,key)['rho_gap'] for key in TERMS}
        base.append({**desc,**vals,'F_minus_T':vals['F']-vals['T']})
        # The all-criteria screen and full footprint are secondary sampling populations.
        if label not in ['plain','inside15','combined']:continue
        draws=choose(x,rng)
        values=[]
        for k,take in enumerate(draws):
            if len(take)<25:continue
            if k==0:
                first.append(x.loc[take,['chrom','center','same','other','focal','partner']].assign(group=group,condition=label))
            s=getstats(q[take])
            out=dict(draw=k,n=len(take),n_chr=x.chrom.iloc[take].nunique(),F_minus_T=s[0,2]-s[1,2],H_minus_T=s[2,2]-s[1,2])
            for j,tag in enumerate(TERMS):
                for h,metric in enumerate(['same','other','gap','closer']):
                    out[f'{tag}_{metric}']=s[j,h]
                if k==0:
                    ref=averaged(q[take],np.ones(len(take)),tag)
                    np.testing.assert_allclose(s[j],[ref[k] for k in ('rho_same','rho_other','rho_gap','closer')],atol=1e-9)
            values.append(out)
        if not values:
            continue
        frame=pd.DataFrame(values).set_index('draw')
        results.append(frame.reset_index().assign(group=group,condition=label))
        for key,x0 in frame.items():
            summary.append(dict(group=group,condition=label,metric=key,draws=len(x0),minimum=x0.min(),
             p05=x0.quantile(.05),median=x0.median(),p95=x0.quantile(.95),maximum=x0.max(),positive=int((x0>0).sum())))
        print(group,label,len(x),int(frame.n.median()),frame[['F_gap','H_gap','T_gap','F_minus_T']].median().round(3).to_dict(),flush=True)
    write(pd.concat(results),'draws.tsv.gz')
    write(pd.concat(first),'first_draw.tsv.gz')
    write(base,'support.tsv')
    write(summary,'draw_summary.tsv')
    report('disjoint')

if __name__=='__main__':repeated()
