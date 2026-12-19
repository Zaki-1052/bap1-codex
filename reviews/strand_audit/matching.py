# reviews/strand_audit/matching.py
"""Post hoc, compare effects after balancing exact eight-base contexts."""
from models import np,pd,X,load,fit,save,report,features,prepare,model_defs,nt,comp,profile

def slopes(w,y,d):
    return (100*np.linalg.solve((d.T*w)@d,d.T@y))[1:5]

def weighted(dat,kind,flag,restriction):
    # Align all relevant observations by the plus-reference word. For two-strand,
    # match genotype samples. For single, match opposite coverage sets.
    pairs=list(prepare(dat,kind))
    if kind=='single':pairs=pairs[::-1]
    (w0,y0),(w1,y1)=pairs
    rows=[]
    for j in range(-1,19):
        a,b,c,d=[arr.sum(0) if j<0 else arr.sum(0)-arr[j] for arr in (w0,w1,y0,y1)]
        w=np.minimum(a,b)*flag
        ma=c/np.where(a>0,a,1.)
        mb=d/np.where(b>0,b,1.)
        if j<0:
            support=dict(common_weight=w.sum(),common_motifs=(w>0).sum(),orig_first=a.sum(),orig_second=b.sum())
        if restriction=='none':
            w0i,w1i=a*flag,b*flag
        else:w0i=w1i=w
        diff=slopes(w1i,w1i*mb,design)-slopes(w0i,w0i*ma,design)
        rows.append(diff)
    return np.stack(rows),support

if __name__=='__main__':
    datasets=load()
    out=[]
    # Global C minus G count and A minus T count on the observed strand.
    skew=np.stack([(nt==b).sum(1)-(nt[comp]==b).sum(1) for b in [b'C',b'A']],axis=1)
    seq=np.column_stack([np.ones(len(X)),X])
    clean=np.array([s.tobytes().count(b'CG')==1 for s in nt])&~profile['risk']
    for spec,design,flag in [('joint',seq,np.ones(len(X),bool)),('cg_skew',np.column_stack([seq,skew[:,0]]),np.ones(len(X),bool)),
                             ('both_skews',np.column_stack([seq,skew]),np.ones(len(X),bool)),
                             ('no_extra_CG_or_limited',seq,clean),('equal_CG',seq,skew[:,0]==0)]:
        for kind in ['both','single']:
            for restriction in ['none','minimum']:
                values=[]
                for b in [1,2]:
                    v,s=weighted(datasets[f'{b}_gain'],kind,flag,restriction)
                    metadata=dict(measure=kind,spec=spec,weight=restriction)
                    values.append(v)
                    for i,feature in enumerate(features):
                        out.append(report(dict(**metadata,pair=b,score=feature,**s),v[:,i]))
                mean=np.mean(values,axis=0)
                for i,feature in enumerate(features):
                    out.append(report(dict(**metadata,pair='mean',score=feature),mean[:,i]))
                out.append(report(dict(**metadata,pair='mean',score='A_minus_D1'),mean[:,0]-mean[:,3]))
    save('matching',out)
