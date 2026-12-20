# reviews/synthesis_recount/code/residual.py
"""Test whether matching the other chromatin changes removes flanking associations."""
from refit import *
from scipy.stats import t as student

def profile(df,weights,fold,idx,chrn):
    result=[]
    for z in PRIMARY:
        a=df[z].loc[idx]
        ctrl=[9-fold,11-fold]
        expr=a[[f'T{k+4}' for k in ctrl]].to_numpy()-a[[f'T{k}' for k in ctrl]].to_numpy()
        cac=(a.CAC_mut-a.CAC_ctrl).to_numpy()
        data=np.column_stack([expr,cac])
        omit=np.arange(20)[:,None]!=chrn[None,:]
        mass=omit*weights[None,:]
        result.append((mass@data)/mass.sum(axis=1)[:,None])
    return np.stack(result)


def main():
    versions()
    peaks,d=centers()
    y,gen,eligible,samples=signal(peaks)
    computed,rotations=reconstruct(peaks,gen,eligible,samples)
    examples=[]
    subs={}
    for rec in rotations.itertuples():
        arm=computed[rec.split,'depth','group']
        for positive,negative in [('U','neither'),('both','A')]:
            v=arm[arm.isin([positive,negative])]
            for fold in [0,1]:
                x=covariates(peaks,d,y,rec,fold)
                for step in ['control','cal_Ac','cal_Ac_ATAC_K36']:
                    if step=='cal_Ac':
                        for key in [*PRIMARY,'full']:
                            x['AcChange_'+key]=y[key,'ac',rec.cal_ac,'mut']-y[key,'ac',rec.cal_ac,'ctrl']
                    elif step=='cal_Ac_ATAC_K36':
                        for mark in ['atac','k36me2']:
                            for key in PRIMARY:
                                x[mark+'change_'+key]=y[key,'adult',mark,'mut']-y[key,'adult',mark,'ctrl']
                    u=x.loc[v.index]
                    w=solve_weights(u,v.to_numpy(),[positive,negative])
                    mu=[]
                    held=[]
                    outcomes_by_arm=[]
                    u0=u.to_numpy(float)
                    for label in [positive,negative]:
                        sel=v.eq(label).to_numpy()
                        mu.append(w[sel]@u0[sel])
                        row=outcomes(d,y,rec,fold,v.index[sel],w[sel])
                        outcomes_by_arm.append(row)
                        held.append(profile(d,w[sel],fold,v.index[sel],peaks.loc[v.index[sel],'chrom_number'].to_numpy()))
                    pair=positive+'_vs_'+negative
                    subs[pair,step,rec.Index,fold]=held[0]-held[1]
                    a,b=outcomes_by_arm
                    std=u0.std(0)
                    gap=max(abs(mu[1]-mu[0])/np.where(std>1.e-7,std,1.))
                    examples.append(dict(contrast=positive+'_vs_'+negative,step=step,rot=rec.Index,fold=fold,
                                         min_ess=min(a['ess'],b['ess']),largest=max(a['largest'],b['largest']),max_gap=gap,
                                         **{k:a[k]-b[k] for k in a if k not in ['n','ess','largest']}))
    p=pd.DataFrame(examples)
    write(p,'residual_fits.tsv')
    m=p.groupby(['contrast','step']).mean(numeric_only=True)
    write(m.reset_index(),'residual_means.tsv')
    intervals=[]
    for (comp,step),src in p.groupby(['contrast','step']):
        folds=[np.mean([subs[comp,step,i,j] for i in range(24)],axis=0) for j in [1,0]]
        reduced=[np.concatenate([t,t[[0]]-t[[2]],t[[0]]-t[[1]]],axis=0) for t in folds]
        for num,label in enumerate(PRIMARY+['core_minus_outer','core_minus_mid']):
            pools=np.column_stack([t[num,:,j] for j in [0,1] for t in reduced])
            em=np.stack([t[num,:,2] for t in reduced]).mean(0)
            for measure,x in [('adult',pools.mean(axis=1)),('CAC',em)]:
                effect=x[0]
                se=np.std(x[1:],ddof=1)*19**(-.5)*18
                error=se*student.ppf(.975,18)
                v=pools[0] if measure=='adult' else np.full(4,np.nan)
                u=np.std(v,ddof=1)*student.ppf(.975,3)/2
                if label in PRIMARY:assert abs(effect-src[label+'_'+measure].mean())<1e-10
                intervals.append((comp,step,label,measure,effect,effect-error,effect+error,effect-u,effect+u,*v))
    out=pd.DataFrame(intervals,columns=['contrast','step','zone','metric','estimate','genome_lo','genome_hi','pool_lo','pool_hi','F1','F2','M1','M2'])
    write(out,'residual_intervals.tsv')
    print(out.query("step=='cal_Ac_ATAC_K36'").round(3).to_string(index=False))
    print(m[['min_ess' ,'largest','max_gap']+[z+'_'+k for z in PRIMARY for k in ['adult','CAC','ub','ac','atac','k36me2']]].round(4).to_string())
    q=p.groupby(['rot','contrast','step']).mean(numeric_only=True).groupby(['contrast','step'])
    print(q[['min_ess','largest','max_gap','mid_adult','mid_CAC','mid_ub','mid_ac','outer_ac']].agg(['min','max']).round(4).to_string())
if __name__=='__main__':main()
