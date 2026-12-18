# investigations/architecture/code/matching.py
"""Independent Dip-C region sets matched on sequence and baseline architecture."""
from conditional import *
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist

def match(d,form):
    # Match within chromosomes by optimal Euclidean distance with calipers.
    # Residualize for sequence first to retain support for both signs.
    a=axes(d).mature.to_numpy()
    Z=covariates(d)['base']
    r=z(residual(a,Z))
    q=np.percentile(r,[25,75])
    keep_low=(r<=q[0])&(a<0)
    keep_high=(r>=q[1])&(a>0)
    basis={'mid':d.raw_B14+d.raw_B56,'early':d.raw_B14,'late':d.raw_B56}
    X=pd.DataFrame(dict(logCpG=np.log(d.cpg),localCpG=d.groupby('chrom').cpg.transform(lambda s:s.rolling(5,center=True,min_periods=1).mean()),
                        score=basis[form]),index=d.index)
    std=z(X.to_numpy())
    pairs=[]
    for c in AUTOS:
        low=np.flatnonzero(keep_low&(d.chrom.to_numpy()==c))
        high=np.flatnonzero(keep_high&(d.chrom.to_numpy()==c))
        dist=cdist(std[high],std[low])
        accept=cdist(std[high],std[low],metric='chebyshev')<=.5
        i,j=linear_sum_assignment(np.where(accept,dist,1.e6))
        for u,v in zip(i,j):
            if accept[u,v]:pairs.append([form,c,high[u],low[v],dist[u,v]])
    p=pd.DataFrame(pairs,columns=['form','chrom','gain','loss','distance'])
    assert p.gain.is_unique and p.loss.is_unique and not set(p.gain)&set(p.loss)
    stats=[]
    raw=X.assign(B14=d.raw_B14,B56=d.raw_B56,dip_change=a,hybrid_change=axes(d).h_age,
                 age_old=d.raw_old-d.raw_B56,central_cpg=d.cpg*1.e6)
    for k in raw:
        y=raw[k].to_numpy()
        x=y[p.gain];w=y[p.loss]
        stats.append([form,k,len(p),keep_high.sum(),keep_low.sum(),x.mean(),w.mean(),(x-w).mean()/y.std(),np.abs(x-w).max()/y.std()])
    return p,stats
def analyze():
    d,a,e,M,b=features()
    mask=read('site_counts.tsv').set_index('idx').loc[d.index].n_common.ge(100).to_numpy()
    d=d[mask]
    gr={k:[r[mask] for r in by_group(M[k])] for k in ('hmc','mc','fraction','total','ub','ac','me3','RNA_gene','RNA_sum')}
    gr.update({k:np.split(b[k][mask],4,axis=1) for k in ['pc','transAB','raw_color','u10_near','u10_trans','trans_near','share']})
    mat={};sd=[]
    for form in ['mid','early','late']:
        p,s=match(d,form)
        sd.extend(s);mat[form]=p
        print(form,len(p),p.chrom.nunique())
    write(pd.DataFrame(sd,columns=['form','metric','pairs','n_gain','n_loss','gain','loss','smd','max_abs_z']),'match_balance.tsv')
    out=[];sample=[]
    for mode in ('value','rank','log'):
        for k,values in gr.items():
            if mode=='log' and k not in ('mc','hmc','total','fraction'):continue
            y=np.column_stack(values)
            if mode=='rank': y=100*rankdata(y,axis=0,nan_policy='omit')/np.isfinite(y).sum(axis=0)
            if mode=='log': y=np.log2(y)
            ni=[g.shape[1] for g in values]
            for form,p in mat.items():
                sel=np.isfinite(y[p.gain]).all(axis=1)&np.isfinite(y[p.loss]).all(axis=1)
                x=y[p.gain[sel]];w=y[p.loss[sel]]
                v=x-w
                cn=np.cumsum(ni)[:-1]
                group=lambda val:np.split(val,cn,axis=1)
                means=lambda val:np.column_stack([u.mean(axis=1) for u in group(val)])
                base=dict(assay=k,match=form,mode=mode)
                if mode=='value' and k!='RNA_gene':
                    for arm,X in [('gain',x),('loss',w)]:
                        for j,col in enumerate(means(X).T):p[k+'_'+arm+'_'+str(j)]=col
                xbar=x.mean(0);wbar=w.mean(0)
                for j,(u,t) in enumerate(zip(xbar,wbar)):
                    sample.append(base|dict(column=j,gain=u,loss=t,diff=u-t))
                keys=CON if len(ni)==4 else {'adult':np.array([-1,1])}
                ch=pd.get_dummies(p.chrom[sel]).to_numpy(float)
                n=ch.shape[1]
                draws=np.random.default_rng(3115).multinomial(n,np.repeat(1/n,n),3000)
                sdraw=draws@(ch.T@means(v))/(draws@ch.sum(0))[:,None]
                for test,c in keys.items():
                    lo,hi=np.quantile(sdraw@c,[.025,.975])
                    record=welch(np.split(v.mean(0),cn),c)
                    record.update(base)
                    record.update(contrast=test,n_pairs=len(v),gain=(means(x)@c).mean(),loss=(means(w)@c).mean(),
                                  chr_lo=lo,chr_hi=hi,positive=((means(v)@c)>0).sum(),negative=((means(v)@c)<0).sum())
                    out.append(record)
    pairs=pd.concat(mat.values())
    for key in ('gain','loss'):
        pairs[key+'_idx']=d.index.to_numpy()[pairs[key]]
        pairs[key+'_center']=d.center.to_numpy()[pairs[key]]
    write(pairs.drop(columns=['gain','loss']),'matched.tsv.gz')
    write(pd.DataFrame(sample),'matched_samples.tsv')
    write(pd.DataFrame(out),'matched_effects.tsv')
if __name__=='__main__':analyze()
