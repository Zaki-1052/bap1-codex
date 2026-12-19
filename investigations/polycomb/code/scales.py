# investigations/polycomb/code/scales.py
"""Test a local H3K36me2 contrast and the accompanying regional change in disjoint windows.

B = H3K36me2 genotype effect away from the landmark.
F = H3K36me2 genotype effect at the landmark minus B.
A high F means relative local retention. Neither quantity measures a reaction rate.
"""
from genes_link import *
from scipy.linalg import lstsq

BASEC=['Fold','Conc_ctrl','lnwidth','ub_c','ub_d','ac_c','ac_d','gc','lnref','lntss','e_me3_c','atac_c','pc_c']
ADD=['e_ub_c','e_ub_d','e_ac_c','e_ac_d','e_me3_d','e_pc_c','e_pc_d','z_c','z_d','ring_c','ring_d',
     'k27me1_c','atac_d','pc_d','b_ac_c','b_ub_c','b_ub_d','b_ac_d','b_atac_d','b_atac_c','sum_c','hmc_c']
SCORES=['me3','k36me2','k36me3','ac','ub','z','atac','ring','zac','k27me1']
CHANGES=['me3_d','k36me2_d','k36me3_d','ac_d','ub_d','z_d','atac_d','ring_d','zac_d','k27me1_d','mc_d','sum_d','hmc_d']
REPORT=['me3_d','b_me3_d','focal_me3','rna_outcome','k36me3_d','b_k36me3_d','z_d','zac_d','sum_d','b_sum_d','hmc_d','b_hmc_d']
BROAD=[*CHANGES,'ub_c','ac_c','atac_c','k36me2_c','k36me3_c','me3_c','sum_c','hmc_c']

def assembly(use,definition):
    allsites,q=datasets(use)
    if definition=='neighborhood':
        d=allsites
        bg=read_ring(use=use).reindex(d.landmark).reset_index(drop=True)
        rna=rnamatrix(d)
        d['rna_start']=rna[:,0,RNA_MATCH].mean(axis=1)
        d['rna_outcome']=(rna[:,1,RNA_TEST]-rna[:,0,RNA_TEST]).mean(axis=1)
        d['rna_check']=d.rna_cov_change
        d['wb_test_d']=np.nan
    else:
        base=q[q.strict_inside] if definition=='inside' else q
        d=one_gene(base,'active')
        regions=pd.read_parquet(RET/'interior.parquet',use_threads=False)
        chosen='distant' if definition=='distant' else 'disjoint'
        bg=regions[regions.definition==chosen].set_index('ensembl').reindex(d.ensembl).reset_index(drop=True)
        selected=bg.tiles.ge(5)&bg.ncg.ge(10)
        d=d[selected].reset_index(drop=True)
        bg=bg[selected].reset_index(drop=True)
        assert d.chrom.equals(bg.chrom)
        d['rna_start']=d.wb_start
        d['rna_outcome']=d.wb_test_d
        d['rna_check']=d.te_d
    columns=list(dict.fromkeys(BROAD+[f for mark in SCORES for g in ['ctrl','mut'] for f in tracknames(mark,g)]))
    d=pd.concat([d,bg[columns].add_prefix('b_')],axis=1)
    assert d.columns.is_unique
    d['focal_me3']=d.me3_d-d.b_me3_d
    d['focal_k36']=d.k36me2_d-d.b_k36me2_d
    d['focal_k363']=d.k36me3_d-d.b_k36me3_d
    d['focal_ac']=d.ac_d-d.b_ac_d
    d['focal_z']=d.z_d-d.b_z_d
    d=d.dropna(subset=BASEC+ADD+REPORT+['rna_start','rna_check']).reset_index(drop=True)
    return d

def libraries(d,mark):
    cols=[f for g in ['ctrl','mut'] for f in tracknames(mark,g)]
    a=fetch('ub','local',columns=['row',*cols]).set_index('row').loc[d.row]
    focus=np.log2(1+a[cols].to_numpy(dtype=float)).reshape(len(d),2,-1)
    bg=np.log2(1+d[['b_'+k for k in cols]].to_numpy(dtype=float)).reshape(len(d),2,-1)
    f=focus[:,1]-focus[:,0];b=bg[:,1]-bg[:,0]
    np.testing.assert_allclose(f.mean(axis=1),d[mark+'_d'],atol=1e-6)
    np.testing.assert_allclose(b.mean(axis=1),d['b_'+mark+'_d'],atol=1e-6)
    return np.stack([b,f-b],axis=2)

def model_covariates(d,mode,definition):
    if mode=='raw':return np.ones((len(d),1))
    cols=BASEC+['rna_start']
    if definition!='neighborhood':cols=cols+['pos','loglength']
    if mode=='extended':cols=cols+ADD
    x=d[cols].astype(float)
    for k in ['ub_c','ub_d','ac_c','ac_d','gc','e_me3_c','rna_start']:
        x[k+'_sq']=x[k]**2
    return np.column_stack((np.ones(len(d)),StandardScaler().fit_transform(x)))

def residual(a,x):
    y=a.reshape(len(a),-1)
    # Constant includes an intercept. Orthogonal projection removes all columns of x.
    b=lstsq(x,y,lapack_driver='gelsy')[0]
    return (y-x@b).reshape(a.shape)

def estimator(lib,Y,X):
    reps=lib.shape[1]
    x=residual(lib,X)
    y=residual(Y,X)
    u=x.mean(axis=1)
    m=u.T@u
    b=u.T@y
    # Replace self-products with between-pair products, estimating signal variance only.
    noise=(x-u[:,None,:]).reshape(-1,2)
    signal=m-noise.T@noise/(reps*(reps-1))
    assert np.all(np.linalg.eigvalsh(signal)>0),np.linalg.eigvalsh(signal)
    faster=(reps**2*m-np.einsum('ijk,ijl->kl',x,x))/(reps*(reps-1))
    np.testing.assert_allclose(signal,faster,atol=1.e-8)
    f=np.linalg.solve(m,b);fc=np.linalg.solve(signal,b)
    return np.vstack([f,f[0]-f[1],fc,fc[0]-fc[1]]),np.r_[np.diag(signal)/np.diag(m),np.linalg.cond(signal)]

def assess(d,mark,mode,definition):
    x=model_covariates(d,mode,definition)
    grp=d.chrom.to_numpy()
    lib=libraries(d,mark)
    targets=[k for k in REPORT+['rna_check','focal_z','focal_ac','focal_k363'] if not k.startswith((mark,'b_'+mark))]
    if mark=='k36me3':targets.remove('focal_k363')
    y=d[targets].to_numpy()
    coef,qc=estimator(lib,y,x)
    leave=[]
    for c in sorted(set(grp)):
        ok=grp!=c
        z,_=estimator(lib[ok],y[ok],x[ok])
        leave.append(z)
    leave=np.stack(leave)
    se=np.sqrt((len(leave)-1)*leave.var(axis=0))
    ci=se*t.ppf(.975,len(leave)-1)
    rows=[]
    for i,name in enumerate(['broad','extra','broad_minus_extra','broad_corr','extra_corr','broad_minus_extra_corr']):
        for j,key in enumerate(targets):
            rows.append(dict(definition=definition,mark=mark,mode=mode,target=key,effect=name,n=len(d),
                         nchrom=len(leave),slope=coef[i,j],se=se[i,j],lo=coef[i,j]-ci[i,j],hi=coef[i,j]+ci[i,j],
                         omit_low=leave[:,i,j].min(),omit_high=leave[:,i,j].max(),
                         broad_reliability=qc[0],extra_reliability=qc[1],condition=qc[2]))
    return pd.DataFrame(rows)

def main(use):
    out=[];sites=[]
    for scheme in ['neighborhood','disjoint','inside','distant']:
        d=assembly(use,scheme)
        print(scheme,len(d),flush=True)
        m=['landmark','chrom','center','rna_start','rna_outcome','rna_check',*CHANGES,*['b_'+k for k in CHANGES],
           'focal_me3','focal_k36','focal_k363','focal_ac','focal_z','Fold']
        if scheme!='neighborhood':m+=['name','ensembl','gene_bp','pos']
        sites.append(d[m].assign(definition=scheme))
        for mark in ['k36me2','k36me3']:
            for mode in ['raw','local','extended']:
                out.append(assess(d,mark,mode,scheme))
    r=pd.concat(out,ignore_index=True)
    t1=r[r['mode'].eq('local')&r.mark.eq('k36me2')&r.target.isin(['me3_d','b_me3_d','focal_me3','rna_outcome','rna_check','b_sum_d','sum_d','b_k36me3_d','z_d'])]
    print(t1.pivot(index=['definition','target'],columns='effect',values='slope').round(3).to_string())
    write(r,TAB/f'scales_{use}.tsv')
    write(pd.concat(sites,ignore_index=True),TAB/f'scales_{use}_observations.tsv.gz',float_format='%.9g')
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('use',choices=['training','holdout','all'])
    main(parser.parse_args().use)
