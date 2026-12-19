# investigations/cerebellar_dnmt/balance.py
"""Rebuild matched weights for each omission. Keep the four sparse libraries separate."""
from study import *
from collections import defaultdict

LEVEL=['T','He_dyad','He_placed']
MOTIF=['T','He_dyad','He_placed','centered']
EXACT=['gain','stable','loss']
THRESHOLD=30


def moments(key,obs,width):
    return np.column_stack([np.bincount(key,minlength=width),
                            *[np.bincount(key,v,minlength=width) for v in obs]])


def collect(comp):
    strata=defaultdict(list)
    words=read(OUT/'scores.tsv.gz').word
    gc=words.str.count('[CG]').to_numpy()-2
    for c,d in data():
        he=rates(d['he']).mean(axis=1)
        available=np.isfinite(he).all(axis=1)
        for j in range(4):
            y=rates(d['g'][:,j])
            keep=available&np.isfinite(y).any(axis=1)
            obs=y[keep]
            call=np.isfinite(obs)
            ref=he[keep].mean(axis=1)
            code=d['code'][keep]
            level=np.nanmean(obs,axis=1)
            placed=np.nanmean(np.where(call,he[keep],np.nan),axis=1)
            cell=gc[code]*10+np.minimum(9,np.floor(np.round(ref/10,6)).astype(int))
            assert cell.min()>=0 and cell.max()<70
            locus,face=np.nonzero(call)
            observed=np.where(face==0,code[locus],comp[code[locus]])
            raw=obs[locus,face]
            target=he[keep][locus,face]
            for g,s,flag in groups(dict(tags=d['tags'][keep])):
                if g=='all':continue
                strata['level',g,s,j].append(moments(cell[flag],
                         [level[flag],ref[flag],placed[flag]],70))
                if g not in EXACT:continue
                ok=flag[locus]
                strata['motif',g,s,j].append(moments(observed[ok],
                         [raw[ok],ref[locus[ok]],target[ok],raw[ok]-ref[locus[ok]]],4096))
        print(c,'tabulated')
    return strata


def effective(n,w):
    return w.sum()**2/np.sum(w**2/n)


def level_est(a):
    # Each row of a is a library within one arm. Use every dyad but restrict
    # mass to the smallest available sample in each T x flank-GC stratum.
    n=a[:,:,0]
    w=n.min(axis=0)
    ok=w>0
    if w.sum()<THRESHOLD:return {},[]
    w=w[ok]
    u=n[:,ok]
    means=((a[:,ok,1:]/u[:,:,None])*w[None,:,None]).sum(axis=1)/w.sum()
    out=dict(zip(LEVEL,means.T))
    out['T_residual']=out['T']-out['He_placed']
    sizes=[dict(available=int(r.sum()),included=int(h.sum()),mass=int(w.sum()),
                effective=effective(h,w),strata=len(w)) for r,h in zip(n,u)]
    return out,sizes


def exact_est(a,comp,delta):
    # Canonical sequence is the lexically earlier of two reverse complements.
    # For each of the 2016 nonpalindromic pairs, standardize both orientations
    # and every library to the smallest cell size.
    plus=np.flatnonzero(np.arange(len(comp))<comp)
    minus=comp[plus]
    assert len(plus)==2016
    v=np.stack([a[:,plus],a[:,minus]],axis=2)
    n=v[:,:,:,0]
    w=n.min(axis=(0,2))
    ok=w>0
    if w.sum()<THRESHOLD:return {},[]
    w=w[ok]
    x=delta[plus[ok]]
    u=n[:,ok]
    means=v[:,ok,:,1:]/u[:,:,:,None]
    lev=(means.mean(axis=2)*w[None,:,None]).sum(axis=1)/w.sum()
    out=dict(zip(MOTIF,lev.T))
    out.pop('centered')
    out['T_residual']=out['T']-out['He_placed']
    # Difference of actual and baseline-centered observations on opposite
    # motif orientations. The two sides can be recovered at distinct loci.
    y=means[:,:,0]-means[:,:,1]
    xx=x.T@(x*w[:,None])
    assert np.linalg.cond(xx)<1.e4
    xy=(x.T*w[None,:])@y
    fit=np.linalg.solve(xx,xy)
    out['A_raw']=fit[:,0,0]
    out['A']=fit[:,0,3]
    out['A_reference']=fit[:,0,2]-fit[:,0,1]
    out['A_net']=out['A']-out['A_reference']
    sizes=[dict(available=int(raw.sum()),included=int(h.sum()),mass=int(2*w.sum()),
                effective=effective(h,np.repeat(w[:,None],2,axis=1)),strata=len(w)) for raw,h in zip(a[:,:,0],u)]
    a_sign=np.sign(x[:,0])
    for label,selected in [('aligned',a_sign*x[:,2]>=.5),('opposed',a_sign*x[:,2]<=-.5)]:
        flag=selected&(abs(x[:,0])>=1)
        mass=w[flag].sum()
        for row in sizes:row[label+'_mass_per_side']=int(mass)
        if mass<THRESHOLD:continue
        yy=(y[:,flag,:]*(a_sign[flag]*w[flag])[None,:,None]).sum(axis=1)/mass
        out[label]=yy[:,3]
        out[label+'_raw']=yy[:,0]
        out[label+'_reference']=yy[:,2]-yy[:,1]
    return out,sizes


def combine(result,denoms,kind,names,group,stats,comp,delta):
    pairs='_vs_'.join(names)
    source=[(g,k) for g in names for k in range(4)]
    grid=defaultdict(dict)
    for s in SCREENS:
        tensors=np.stack([omissions(np.stack(stats[kind,g,s,k])) for g,k in source],axis=1)
        for omit,a in enumerate(tensors):
            obs,info=level_est(a) if kind=='level' else exact_est(a,comp,delta)
            if not omit:
                for (g,k),row in zip(source,info):
                    denoms.append(dict(method=kind,match=pairs,screen=s,group=g,sample=LIBS[k],**row))
            for key,value in obs.items():grid[key][s,omit]=value
    for key,h in grid.items():
        if len(h)<80:continue
        z=np.stack([h[s,omit] for s in SCREENS for omit in range(20)]).reshape(4,20,len(names),4)
        targets={name:z[:,:,i] for i,name in enumerate(names)}
        if len(names)==2:
            targets[group]=z[:,:,0]-z[:,:,1]
        for name,v in targets.items():
            ctrl=v[:,:,:2].mean(axis=2)
            mut=v[:,:,2:].mean(axis=2)
            for sample,a in zip(LIBS[:4]+['control','deletion','difference'],
                                [*v.transpose(2,0,1),ctrl,mut,mut-ctrl]):
                result.append(dict(method=kind,match=pairs,group=name,sample=sample,metric=key,**summary(a)))


def main():
    delta,comp=score_table()
    stats=collect(comp)
    result=[];denoms=[]
    for a,b in CONTRASTS:
        combine(result,denoms,'level',[a,b],a+'_minus_'+b,stats,comp,delta)
    for names in [['gain'],['stable'],['loss'],['gain','stable'],['gain','loss']]:
        combine(result,denoms,'motif',names,'_minus_'.join(names),stats,comp,delta)
    table=pd.DataFrame(result)
    write(table,OUT/'balanced_effects.tsv.gz',float_format='%.10g')
    write(pd.DataFrame(denoms),OUT/'balanced_support.tsv',float_format='%.10g')
    print(table.query("sample=='difference' and metric in ['T','A','A_net']"
        " and (group.str.contains('_minus_') or match==group)").round(3).to_string(index=False))


if __name__=='__main__':main()
