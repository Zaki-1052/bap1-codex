# investigations/architecture/code/joint.py
"""Separate alignment with partner CpG changes and with distance shifts."""
from conditional import *
from contact import CHD

def run():
    d,a,e,M,b=features()
    g=read('public_all.tsv.gz').set_index('idx').loc[d.index]
    r=read('public_u10_near.tsv.gz').set_index('idx').loc[d.index]
    q=read('public_u10_trans.tsv.gz').set_index('idx').loc[d.index]
    X=lambda name:z(d['raw_'+name[1]].to_numpy()-d['raw_'+name[0]].to_numpy())
    R=lambda name:z(r[name[1]].to_numpy()-r[name[0]].to_numpy())
    rel={'B':('B14','B56'),'L':('B14L','B56L'),'H':('B14H','B56H'),'F':('F14','F56')}
    predictors=[('B','B'),('H','L'),('L','H'),('B','F'),('F','B'),('F','F')]
    Z=covariates(d)
    measures={k:np.split(b[k],4,axis=1) for k in ['pc','raw_all','u10_near','u10_trans','transAB']}
    measures.update({k:by_group(M[k]) for k in ['mc','hmc','total','fraction','ub','RNA_gene']})
    measures.update({'Chd4_range':np.split(r[CHD].to_numpy(),2,axis=1),'Chd4_color':np.split(g[CHD].to_numpy(),2,axis=1)})
    rows=[];libs=[]
    for xlab,rlab in predictors:
        raw_x=X(rel[xlab]);raw_r=R(rel[rlab])
        for control in ['none','base','comp']:
            C=Z[control]
            for mark,groups in measures.items():
                Y=np.column_stack(groups)
                valid=np.isfinite(Y).all(axis=1)
                adj=C[valid] if C is not None else None
                Xr=residual(np.column_stack([raw_x,raw_r])[valid],adj)
                y=residual(Y[valid],adj)
                idx=np.cumsum([v.shape[1] for v in groups])[:-1]
                mean=np.column_stack([v.mean(1) for v in np.split(y,idx,axis=1)])
                coef=np.linalg.lstsq(Xr,y,rcond=None)[0]
                for dimension,key in enumerate(['CpG','range']):
                    design=dict(CpG_source=xlab,range_source=rlab,adjustment=control,assay=mark,predictor=key)
                    xx=residual(Xr[:,dimension],Xr[:,[1-dimension]])
                    np.testing.assert_allclose(coef[dimension],slope(xx,y),atol=1e-7)
                    var=CON if len(groups)==4 else {'Chd4':np.array([-1,1])}
                    chrom=chromstats(d.chrom.to_numpy()[valid],xx,mean@np.stack(list(var.values())).T)
                    for j,(tag,c) in enumerate(var.items()):
                        rows.append(design|dict(contrast=tag,n=valid.sum(),sd_after_adjustment=xx.std(),
                                    reference_r=np.corrcoef(Xr.T)[0,1],**welch(np.split(coef[dimension],idx),c),**chrom.iloc[j].to_dict()))
                    for j,sample in enumerate(coef[dimension]):libs.append(design|dict(column=j,estimate=sample))
    t=pd.DataFrame(rows)
    print(t.query("CpG_source=='B' & range_source=='B' & adjustment=='none' & assay in ['pc','u10_near','hmc'] & contrast in ['controlAge','interaction']").round(5).to_string(index=False))
    write(t,'joint.tsv')
    write(pd.DataFrame(libs),'joint_profiles.tsv')
if __name__=='__main__':run()
