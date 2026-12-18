# investigations/architecture/code/perturbations.py
"""Do two perturbations affect the same loci after removing reference axes?"""
from contact import *
from conditional import features

def bootstrap(x,y,ch):
    codes=pd.get_dummies(ch,dtype=float).to_numpy()
    X=np.column_stack([np.ones(len(x)),x,y,x**2,y**2,x*y])
    rng=np.random.default_rng(1984)
    w=rng.multinomial(19,np.repeat(1/19,19),4000)
    a=w@(codes.T@X)
    n,x,y,xx,yy,xy=a.T
    r=(xy-x*y/n)/np.sqrt((xx-x*x/n)*(yy-y*y/n))
    return np.quantile(r,[.025,.975])
def run():
    d,a,e,M,b=features()
    valid=np.zeros(N,bool);valid[d.index]=True
    y={k:[] for k in ['raw_all','u10_near','u10_trans','trans_near','raw_near','raw_ultra','raw_trans']}
    for lib in CHD:
        score=matrix_scores(full(packed(lib)),valid)
        for key in y:
            if key.startswith('raw_'):v=score[key[4:]]
            else:
                h,j=key.replace('u10','ultra').split('_')
                v=np.log2(score['w_'+h]/score['w_'+j])
            y[key].append(v)
    Z=covariates(d)
    additional={'temporal':np.column_stack([Z['base'],z(a[['neonatal','early','late','aged']].to_numpy())]),
                'composition':np.column_stack([Z['comp'],z(a[['neonatal','early','late','aged']].to_numpy())])}
    rows=[]
    for assay in y:
        Y=np.stack(y[assay]).T
        lab=b[assay]
        for model,C in [('none',None),*additional.items()]:
            Xr=residual(lab,C);Yr=residual(Y,C)
            for subset,idx in [('all',[0,1,2,3,4,5]),('omit_lowest',[1,2,4,5])]:
                U,V=np.split(Yr[:,idx],2,axis=1)
                delta=V.mean(1)-U.mean(1)
                for contrast,x in effects(Xr).items():
                    lo,hi=bootstrap(delta,x,d.chrom)
                    row=dict(assay=assay,cov=model,subset=subset,target=contrast,n=len(d),r=np.mean(z(delta)*z(x)),rho=rho(delta,x),
                             chr_lo=lo,chr_hi=hi)
                    # Project the average genotype difference in each study on
                    # individual-library differences in the other.
                    cy=slope(z(x),Yr[:,idx])
                    bl=slope(z(delta),Xr)
                    for key,info in [('Chd4',welch(np.split(cy,2),[-1,1])),('Bap1',welch(np.split(bl,4),CON[contrast]))]:
                        for field,val in info.items():row[key+'_'+field]=val
                    rows.append(row)
    out=pd.DataFrame(rows)
    print(out.query("target in ['P13','adult'] & assay in ['raw_all','u10_near']").iloc[:,:9].round(3).to_string(index=False))
    write(out,'cross_perturbation.tsv')
if __name__=='__main__':run()
