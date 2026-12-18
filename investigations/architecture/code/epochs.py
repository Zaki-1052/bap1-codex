# investigations/architecture/code/epochs.py
"""Assess which temporal contrasts survive control for neighboring age windows."""
from conditional import *
def run():
    d,a,e,M,b=features()
    models={'broad':[('B0','B14'),('B14','B56'),('B56','old')],
            'split':[('B0','B14'),('B14','B21'),('B21','B56'),('B56','old')],
            'two':[('B0','B14'),('B14','B56')],
            'hybrid':[('F0','F14'),('F14','F56')],
            'stage':[('S1','S2'),('S2','S4'),('S4','S5')]}
    groups={k:np.split(b[k],4,axis=1) for k in ['pc','transAB','raw_color','u10_near']}
    groups.update({k:by_group(M[k]) for k in ['hmc','mc','fraction','total','RNA_gene']})
    rows=[]
    for model,intervals in models.items():
        X=np.column_stack([z((d['raw_'+second]-d['raw_'+first]).to_numpy()) for first,second in intervals])
        for label,ctrl in [('mutual',None),('base',covariates(d)['base'])]:
            for index,interval in enumerate(intervals):
                cond=np.delete(X,index,1)
                if ctrl is not None:cond=np.column_stack([cond,ctrl])
                x=X[:,index]
                for target,g in groups.items():
                    Y=np.column_stack(g)
                    keep=np.isfinite(Y).all(axis=1)
                    Xr=residual(x[keep],cond[keep]); Yr=residual(Y[keep],cond[keep])
                    obs=slope(Xr,Yr)
                    chunks=np.cumsum([h.shape[1] for h in g])[:-1]
                    avg=np.stack([m.mean(axis=1) for m in np.split(Yr,chunks,axis=1)],axis=1)
                    contrasts=avg@np.stack(list(CON.values())).T
                    ch=chromstats(d.chrom.to_numpy()[keep],Xr,contrasts)
                    for j,(key,c) in enumerate(CON.items()):
                        stat=welch(np.split(obs,chunks),c)
                        rows.append(dict(model=model,cov=label,interval='-'.join(interval),target=target,contrast=key,
                                         x_sd=Xr.std(),partial_r=np.mean(z(Xr)*z(contrasts[:,j])),**stat,**ch.iloc[j].to_dict()))
    table=pd.DataFrame(rows)
    print(table.query("target=='pc' & contrast in ['P13','adult','interaction'] & model in ['two','hybrid']").round(4).to_string(index=False))
    write(table,'epochs.tsv')
if __name__=='__main__':run()
