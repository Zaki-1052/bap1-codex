# investigations/architecture/code/range_test.py
"""Distinguish a change in partner composition from a shift of contact range."""
from contact import *
def channels(d,label,version,partner):
    use=np.zeros(N,bool);use[d.index]=True
    p={'common':use,'full':AUT}[partner]
    x=full(packed(label,version=='balanced'))[use][:,p]
    chrA=pd.Categorical(BINS.chrom,categories=CHRS).codes
    same=chrA[use,None]==chrA[None,p]
    pos=BINS.center.to_numpy()//SIZE
    delta=np.where(same,np.abs(pos[use,None]-pos[None,p]),999)
    sel={'trans':delta==999,'local':delta==0,'near':(delta>0)&(delta<10),'short':(delta>0)&(delta<3),
         'mid':(delta>=3)&(delta<10),'u10':(delta>=10)&same,'u20':(delta>=20)&same,'u40':(delta>=40)&same,
         'u5':(delta>=5)&same}
    return {k:(x*mask).sum(axis=1) for k,mask in sel.items()}
def logratios(amount):
    v={}
    for l,r in [('u10','trans'),('u10','near'),('trans','near'),('u10','local'),('trans','local'),
                ('u5','trans'),('u20','trans'),('u40','trans'),('u10','short'),('u10','mid')]:
        a=amount[l];b=amount[r]
        v[l+'_'+r]=np.log2(np.divide(a,b,out=np.full_like(a,np.nan),where=(b>0)&(a>0)))
    v['share']=100*amount['u10']/(amount['trans']+amount['u10']+amount['near'])
    return v
def test(d,mat,parameters,x0,covs,scores):
    lib=[];ans=[]
    C=covariates(d)
    for met,y in mat.items():
        for k in covs:
            for axis,x in x0.items():
                if (met not in ('share','u10_trans','u10_near')) and (k!='none' or axis!='mature'): continue
                if k!='none' and axis!='mature':continue
                z0=C[k]
                good=np.isfinite(y).all(axis=1)
                t,v=projections(z(x[good]),y[good],d.chrom.to_numpy()[good],None if z0 is None else z0[good],boot=True)
                ids=parameters|dict(metric=met,predictor=axis,cov=k)
                if 'B14' in scores:
                    for name,s0,s1 in [('normal_age','B14','B56'),('normal_F','F14','F56')]:
                        w=scores[s1][met]-scores[s0][met]
                        valid=good&np.isfinite(w)
                        q=None if z0 is None else z0[valid]
                        ids[name]=slope(residual(z(x[valid]),q),residual(w[valid],q))
                ans.append(t.assign(**ids))
                lib.append(ids|dict(zip(LIB,v)))
    return pd.concat(ans),pd.DataFrame(lib)
def run(late):
    d,b=load()
    a=axes(d)
    tables=[];samples=[]
    for form,targets in [('raw','full'),('raw','common'),('balanced','common')]:
        if late and targets=='full':continue
        metadata=dict(form=form,partners=targets)
        print(metadata)
        labels=LIB+(['B14','B56','B21','B28','F14','F56','B7','B0','old','Astm','MLIm','Oligm','PC2m'] if late else [])
        results={}
        for label in labels:
            print(label)
            sums=channels(d,label,form,targets)
            results[label]=logratios(sums)
            if targets=='common' and label in LIB:
                np.testing.assert_allclose(results[label]['share'],100*b[form+'_w_ultra'][:,LIB.index(label)],atol=1.e-6)
        if targets=='common' and form=='raw':
            out=pd.DataFrame({name+'__'+k:v for name,g in results.items() for k,v in g.items()},index=d.index)
            write(out.reset_index(),'range_values.tsv.gz')
        Y={k:np.column_stack([results[label][k] for label in LIB]) for k in results[LIB[0]]}
        table,sample=test(d,Y,metadata,{k:a[k].to_numpy() for k in ['mature','early','late','h_age','aged','same_day','neonatal']},
                          ['none','base','comp'],results)
        tables.append(table)
        samples.append(sample)
    prefix='external_' if late else ''
    write(pd.concat(tables),prefix+'range_effects.tsv')
    write(pd.concat(samples),prefix+'range_scores.tsv')
    print(tables[-1].query("predictor=='mature' & cov=='none' & metric in ['u10_trans','u10_near','trans_near','u10_local','trans_local']").round(4)[['contrast','metric','estimate','lo','hi','pearson','chr_lo','chr_hi']].to_string(index=False))
if __name__=='__main__':
    run(sys.argv[1]=='external')
