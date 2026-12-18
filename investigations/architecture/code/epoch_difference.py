# investigations/architecture/code/epoch_difference.py
"""Test genotype-by-age differences between the two reference coefficients directly."""
from conditional import *
def run():
    d,a,e,M,b=features()
    rows=[];samples=[]
    # The two transitions can use different nuclei at their shared age.
    sets=[('C57','B0','B14','B14','B56'),('C57_LH','B0','B14L','B14H','B56'),
          ('C57_HL','B0','B14H','B14L','B56'),('F1','F0','F14','F14','F56'),
          ('C57_F1','B0','B14','F14','F56'),('F1_C57','F0','F14','B14','B56'),
          ('P7','B7','B14','B14','B56'),('stage','S1','S2','S2','S4')]
    measurements={k:np.split(b[k],4,axis=1) for k in ['pc','transAB','raw_color','u10_near']}
    measurements.update({k:by_group(M[k]) for k in ['hmc','mc','fraction','total','RNA_gene']})
    for source,s,t,u,v in sets:
        def diff(a,b):return (d['raw_'+b]-d['raw_'+a]).to_numpy()
        for mark,groups in measurements.items():
            raw=np.column_stack(groups)
            keep=np.isfinite(raw).all(axis=1)
            rng=np.random.default_rng(4299)
            chrom=pd.get_dummies(d.chrom[keep],dtype=float)
            boot=rng.multinomial(19,np.repeat(1/19,19),4000)
            X=np.column_stack([z(diff(s,t)),z(diff(u,v))])[keep]
            y=raw[keep]
            N=np.cumsum([a.shape[1] for a in groups])[:-1]
            for model,q in [('joint',None),('base',covariates(d)['base'][keep])]:
                # x coefficients from a joint regression. Contrast against
                # each other directly, using a shared sample per coefficient.
                A=residual(X,q);B=residual(y,q)
                coef=np.linalg.lstsq(A,B,rcond=None)[0]
                for j,(first,second) in enumerate(coef.T):
                    samples.append([source,mark,model,j,first,second])
                contrast=coef[0]-coef[1]
                score=np.split(contrast,N)
                # Resample whole chromosomes conditional on fitted covariate
                # residuals. Re-estimate both coefficients on every draw.
                X1=np.column_stack([A,np.ones(len(A))])
                cov=np.stack([X1[ids].T@np.column_stack([X1,B])[ids] for ids in (chrom.iloc[:,i].to_numpy().astype(bool) for i in range(19))])
                covs=np.einsum('dc,cij->dij',boot,cov)
                co=np.linalg.solve(covs[:,:,:3],covs[:,:,3:])
                vs=np.column_stack([g.mean(axis=1) for g in np.split(co[:,0]-co[:,1],N,axis=1)])
                for k,c in CON.items():
                    lo,hi=np.quantile(vs@c,[.025,.975])
                    rows.append(dict(source=source,assay=mark,model=model,contrast=k,**welch(score,c),chr_lo=lo,chr_hi=hi))
    out=pd.DataFrame(rows)
    print(out.query("assay=='pc' and contrast=='interaction'").round(4).to_string(index=False))
    write(out,'epoch_difference.tsv')
    write(pd.DataFrame(samples,columns=['source','assay','model','sample_column','neonatal','mature']),'epoch_samples.tsv')
if __name__=='__main__':run()
