# investigations/architecture/code/comparator_explain.py
"""Separate response to the Chd4 perturbation from shared genomic features."""
from conditional import *
def run():
    d,a,e,M,b=features()
    peak=read('chd4_dnase_regions.tsv').set_index('idx').loc[d.index]
    ok=np.isfinite(e['hmc']['adult'])&(peak.n>=10).to_numpy()
    normal=np.column_stack([np.log(peak.n.to_numpy()[ok]),peak.base.to_numpy()[ok],
           covariates(d)['comp'][ok],a.loc[ok,['neonatal','early','late','aged']]])
    X=z(peak['mean'].to_numpy()[ok])
    y=e['hmc']['adult'][ok]
    ages=[x[ok] for x in by_group(M['hmc'])]
    baseline=np.column_stack([e[k][field][ok] for k in ['pc','transAB','u10_near','ub','ac','me3']
          for field in ['P12avg','base']]+[e[k]['base'][ok] for k in ['RNA_sum','RNA_sub','atac','k36me2','k36me3']])
    delta=np.column_stack([e[k]['adult'][ok] for k in ['pc','transAB','u10_near','ub','ac','me3','RNA_sum','RNA_sub','atac','k36me2','k36me3']])
    c=d.chrom.to_numpy()[ok]
    n=len(c)
    models={'sequence_age_identity':normal,'normal_and_baseline':np.column_stack([normal,baseline]),
            'normal_baseline_deltas':np.column_stack([normal,baseline,delta]),
            'normal_baseline_earlyDNA':np.column_stack([normal,baseline,e['hmc']['P12avg'][ok],e['hmc']['P13'][ok]])}
    rows=[];cross=[];perm=[]
    for model,B in models.items():
        r1=residual(X,B)
        r2=residual(y,B)
        p=np.mean(z(r1)*z(r2))
        # Identical permutation applied within chromosomes in their genomic order.
        rng=np.random.default_rng(981)
        dist=np.zeros(2000)
        for name in AUTOS:
            part=z(r1)[c==name]
            alt=z(r2)[c==name]
            shifts=rng.integers(len(part),size=len(dist))
            dist+=part[(np.arange(len(part))+shifts[:,None])%len(part)]@alt/len(X)
        perm.append([model,n,p,*np.quantile(dist,[.025,.975]),np.sum(abs(dist)>=abs(p)),len(dist)])
        for algorithm in ('ridge','tree'):
            pred0=crosspred(y,B,c,algorithm,25)
            pred1=crosspred(y,np.column_stack([B,X]),c,algorithm,25)
            base=(y-pred0)**2
            add=(y-pred1)**2
            den=(y-y.mean())**2
            ch=pd.get_dummies(c,dtype=float).to_numpy()
            boot=rng.multinomial(ch.shape[1],np.repeat(1/ch.shape[1],ch.shape[1]),3000)
            lo,hi=np.quantile((boot@(ch.T@(base-add)))/(boot@(ch.T@den)),[.025,.975])
            rows.append([model,algorithm,n,p,1-base.sum()/den.sum(),1-add.sum()/den.sum(),(base-add).sum()/den.sum(),lo,hi])
        # Alternate held-out cohort combinations with one reference sex of each
        # per arm. Use a common adult subset in each genotype for contrast.
        for i in [0,1]:
            for j in [2,3]:
                sel=[i,j]
                hold=sorted(set(range(4))-set(sel))
                y0=ages[3][:,hold].mean(1)-ages[2][:,hold].mean(1)
                mature=ages[2][:,sel].mean(1)
                early=ages[0].mean(1)
                for label,Z in [('none',B),('young_level',np.column_stack([B,early])),
                                ('control_trajectory',np.column_stack([B,mature,early,early**2,mature**2]))]:
                    xr=residual(X,Z);yr=residual(y0,Z)
                    cross.append([model,i,j,label,np.mean(z(xr)*z(yr)),slope(xr,yr)])
    result=pd.DataFrame(rows,columns=['background','model','n','partial_r','baseline_Q2','Q2_with_Chd4','gain','chr_lo','chr_hi'])
    folds=pd.DataFrame(cross,columns=['background','CtrlF','CtrlM','adjust','partial_r','slope'])
    write(result,'chd4_explain.tsv')
    write(folds,'chd4_split.tsv')
    write(pd.DataFrame(perm,columns=['model','n','r','null_lo','null_hi','n_abs_ge','draws']),'chd4_rotations.tsv')
    print(result.round(5).to_string(index=False))
    print(folds.groupby(['background','adjust']).agg({'partial_r':['mean','min','max'],'slope':'mean'}).round(4).to_string())
if __name__=='__main__':run()
