# investigations/architecture/code/partners_range.py
"""Vary nuisance adjustments and the distance denominator after the joint fit."""
from conditional import *
from contact import packed

def run():
    d,a,e,M,b=features()
    ref=read('public_u10_near.tsv.gz').set_index('idx').loc[d.index]
    # Independent reconstruction of the range ratios from matrix indices.
    ratio={}; mid={}
    codes=pd.factorize(d.chrom)[0]
    distance=np.abs(np.subtract.outer(d.center.values,d.center.values))//SIZE
    distance[codes[:,None]!=codes]=999
    sets={'B':('B14','B56'),'F':('F14','F56')}
    values={}
    for label in ['B14','B56','F14','F56']:
        mat=full(packed(label))[np.ix_(d.index,d.index)]
        far=(mat*((distance>=10)&(distance<999))).sum(1)
        for start in [1,2,3]:
            near=(mat*((distance>=start)&(distance<10))).sum(1)
            values[label,start]=np.log2(far/near)
            if start==1:np.testing.assert_allclose(values[label,start],ref[label],atol=1e-9)
    metrics={k:np.split(b[k],4,axis=1) for k in ['pc','u10_near','transAB']}
    metrics.update({k:by_group(M[k]) for k in ['hmc','mc','total','fraction','RNA_gene','ac','me3','ub']})
    frame=[];checks=[]
    for sample,(p,q) in sets.items():
        for start in [1,2,3]:
            reg=z(values[q,start]-values[p,start])
            x=z(d['raw_'+q].to_numpy()-d['raw_'+p].to_numpy())
            state=z(values[q,start]+values[p,start])
            Z=covariates(d)
            for model,C in [('raw',None),('state',np.column_stack([Z['base'],state,state**2])),
                            ('cell',np.column_stack([Z['comp'],state,state**2]))]:
                for mark,groups in metrics.items():
                    y=np.column_stack(groups);ok=np.isfinite(y).all(1)
                    mask=None if C is None else C[ok]
                    ctrl=residual(np.column_stack([x[ok],reg[ok]]),mask)
                    Y=residual(y[ok],mask)
                    n=np.cumsum([g.shape[1] for g in groups])[:-1]
                    mean=np.column_stack([u.mean(1) for u in np.split(Y,n,axis=1)])
                    for mode in ('marginal','joint'):
                        for j,key in enumerate(('CpG','range')):
                            u=ctrl[:,j]
                            yy=Y
                            if mode=='joint':
                                u=residual(u,ctrl[:,[1-j]])
                                yy=residual(Y,ctrl[:,[1-j]])
                            score=np.split(slope(u,yy),n)
                            mm=np.column_stack([v.mean(1) for v in np.split(yy,n,axis=1)])
                            for k,c in CON.items():
                                record=welch(score,c)
                                frame.append(dict(source=sample,minimum=start,model=model,assay=mark,mode=mode,dimension=key,
                                    contrast=k,n=len(u),partial_r=np.mean(z(u)*z(mm@c)),r_axes=np.corrcoef(ctrl.T)[0,1],**record))
    t=pd.DataFrame(frame)
    print(t.query("source=='B' and minimum==1 and assay in ['hmc','pc','u10_near'] and contrast=='interaction'").round(4).to_string(index=False))
    write(t,'joint_sensitivity.tsv')
if __name__=='__main__':run()
