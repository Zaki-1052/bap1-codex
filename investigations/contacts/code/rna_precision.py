# investigations/contacts/code/rna_precision.py
"""Sensitivity of partial covariance to finite precision of matched RNA differences."""
from common import *
from rna_adjust import inputs,STRUCT,PC,UK
from count_rna import LIBS
from itertools import product

NUM=7
TERMS=['level','level_squared','shift','shift_level']
GROUPS=['local','100kb','500kb']
PAIRS=[('PC1',PC,'fraction'),('ub',UK,'total')]

def paired_rna(d):
    log=pd.read_csv(OUT/'rna_bin_logcpm.tsv.gz',sep='\t')
    lib=pd.read_csv(OUT/'rna_bin_libraries.tsv',sep='\t')
    assert lib['sample'].to_list()==LIBS
    for f in ['sex','age_days']:
        assert np.array_equal(lib[f].values[:NUM],lib[f].values[NUM:])
    assert d[['chrom','start']].equals(log[['chrom','start']])
    fields=['chrom','start','end']
    counts=pd.read_csv(OUT/'rna_bin_counts.tsv.gz',sep='\t')
    counts=d[fields].merge(counts,on=fields,how='left',validate='one_to_one')
    values=counts[LIBS].to_numpy()*1.e6/lib.effective.to_numpy()[None,:]
    arrays=[log[LIBS].to_numpy()]
    for bp in [100000,500000]:
        neighbors=np.zeros_like(values)
        for c,q in d.groupby('chrom',sort=False):
            pos=q.start.to_numpy()
            x=values[q.index]
            total=np.vstack([np.zeros(14),np.cumsum(x,axis=0)])
            lo=pos.searchsorted(pos-bp)
            hi=pos.searchsorted(pos+bp,side='right')
            neighbors[q.index]=(total[hi]-total[lo]-x)/np.maximum(1,hi-lo-1)[:,None]
        arrays.append(np.log2(neighbors+.1))
    sets=[]
    for a,k in zip(arrays,['cov','near_100','near_500'],strict=True):
        mean=.5*(a[:,:NUM]+a[:,NUM:])
        shift=a[:,NUM:]-a[:,:NUM]
        np.testing.assert_allclose(mean.mean(axis=1),d[k+'_mean'],atol=1.e-7)
        np.testing.assert_allclose(shift.mean(axis=1),d[k+'_change'],atol=1.e-7)
        # Compute the nonlinear terms within pairs before averaging, so that
        # the seven pseudo-replicates need not borrow one another's measurements.
        sets.extend([mean,mean**2,shift,mean*shift])
    assert len(sets)==len(TERMS)*len(GROUPS)
    return np.stack(sets,axis=2)

def prepare(d,rna,marked):
    f=[t for t in STRUCT+[PC] if t!=marked]
    b=d[f].to_numpy(dtype=float)
    b=(b-b.mean(axis=0))/b.std(axis=0)
    b=np.column_stack([np.ones(len(d)),b])
    values=np.column_stack([d[marked],d.adult_fraction_response,d.adult_total_response,
                            rna.reshape(len(d),-1)])
    return b,values

def moments(b,y):
    # Condense the large projection into a small matrix per leave-one-chromosome-out test.
    k=b.shape[1]
    allvar=np.column_stack([b,y])
    v=allvar.T@allvar
    g=v[:k,:k]
    z=v[:k,k:]
    return (v[k:,k:]-z.T@np.linalg.solve(g,z))/len(b)

def evaluate(matrix,outcome,feature_ix,keep,sign=None):
    m=len(keep)
    p=len(TERMS)*len(GROUPS)
    k=len(feature_ix)
    q=1 if outcome=='fraction' else 2
    ids=[0,q]+[3+i*p+j for i in keep for j in feature_ix]
    a=matrix[np.ix_(ids,ids)]
    if sign is not None:
        ss=[1,1]+[sign[i] if j%4>=2 else 1 for i in keep for j in feature_ix]
        a=a*np.outer(ss,ss)
    r=a[2:,2:].reshape(m,k,m,k)
    cross=a[:2,2:].reshape(2,m,k).mean(axis=1)
    measured=r.mean(axis=(0,2))
    distinct=(r.sum(axis=(0,2))-np.einsum('ijil->jl',r))/(m*(m-1))
    assert np.allclose(distinct,distinct.T)
    def compare(u,condition):
        block=np.block([[a[:2,:2],cross],[cross.T,u]])
        # Mixed genotype sign assignments can make between-pair variance
        # estimates negative. Such a matrix cannot define a correlation.
        assert np.isfinite(block).all()
        if np.min(np.diag(block))<=0:
            return [condition,np.nan,np.nan,np.nan,np.nan,np.nan,np.nan]
        sd=np.sqrt(np.diag(block))
        rho=block/np.outer(sd,sd)
        eig=np.linalg.eigvalsh(rho)
        if eig.min()<=0:
            return [condition,eig.min(),np.nan,np.nan,np.nan,np.nan,np.nan]
        adj=a[:2,:2]-cross@np.linalg.solve(u,cross.T)
        partial=adj[0,1]/np.sqrt(np.prod(np.diag(adj)))
        return [condition,eig.min(),adj[0,0],adj[1,1],adj[0,1],partial,adj[0,1]/adj[0,0]]
    return [compare(measured,'measured'),compare(distinct,'cross_pair')]

def original(a,y):
    i=1 if y=='fraction' else 2
    x=a[np.ix_([0,i],[0,i])]
    return ['before_RNA',np.nan,x[0,0],x[1,1],x[0,1],x[0,1]/np.sqrt(np.prod(np.diag(x))),x[0,1]/x[0,0]]

def main():
    info()
    d=inputs()
    y=paired_rna(d)
    in_all=np.arange(NUM)
    stats=[]; relabel=[]; reliabilities=[]
    for label,feature,outcome in PAIRS:
        b,r=prepare(d,y,feature)
        gram=moments(b,r)
        # Independent check of covariance projection on the original data.
        z=r-b@np.linalg.lstsq(b,r,rcond=None)[0]
        np.testing.assert_allclose(gram,z.T@z/len(z),atol=1.e-9)
        ik=1 if outcome=='fraction' else 2
        for k,name in enumerate([f'{g}_{t}' for g in GROUPS for t in TERMS]):
            v=z[:,3:].reshape(len(z),NUM,-1)[:,:,k]
            v2=v.T@v/len(v)
            true_cov=(v2.sum()-np.trace(v2))/(NUM*(NUM-1))
            reliabilities.append([label,name,v2.mean(),true_cov,true_cov/v2.mean()])
        panels={'local_level':[0,1],'local_shift':[2],'local':list(range(4)),
                'spatial_level':[0,1,4,5,8,9],'spatial_shift':[2,6,10],
                'spatial_linear':[0,2,4,6,8,10],'spatial':list(range(12))}
        # Check partial correlations against directly regressed pooled observations.
        x=np.column_stack([b,y.mean(axis=1)])
        response=r[:,[0,ik]]
        res=response-x@np.linalg.lstsq(x,response,rcond=None)[0]
        truth=np.corrcoef(res.T)[0,1]
        trial=evaluate(gram,outcome,panels['spatial'],in_all)[0][5]
        np.testing.assert_allclose(trial,truth,atol=1.e-10)
        def collect(matrix,keep,omit):
            stats.append([label,outcome,'none',omit,*original(matrix,outcome)])
            for tag,ix in panels.items():
                for result in evaluate(matrix,outcome,ix,keep):
                    stats.append([label,outcome,tag,omit,*result])
        collect(gram,in_all,'none')
        for pair in in_all: collect(gram,in_all[in_all!=pair],f'pair{pair+1}')
        for c in AUTOS:
            keep=d.chrom.ne(c).to_numpy()
            collect(moments(b[keep],r[keep]),in_all,c)
        for sign in product([-1,1],repeat=NUM):
            prior=original(gram,outcome)
            for tag in ['local','spatial']:
                for result in evaluate(gram,outcome,panels[tag],in_all,sign):
                    relabel.append([label,outcome,tag,sum(sign)==7,''.join('+' if s>0 else '-' for s in sign),
                                    result[0],result[5],abs(prior[5])-abs(result[5])])
    frame=pd.DataFrame(stats,columns=['predictor','outcome','design','omit','RNA','min_eigen',
                                      'variance_x','variance_y','covariance','partial_r','slope'])
    print(frame[frame.omit=='none'].round(4).to_string(index=False))
    print('Nonpositive adjusted covariance matrices',(frame.min_eigen<=0).sum())
    tsv(frame,'rna_precision.tsv')
    perm=pd.DataFrame(relabel,columns=['predictor','outcome','design','actual','sign','RNA','partial_r','attenuation'])
    summary=[]
    for group,q in perm.groupby(['predictor','outcome','design','RNA']):
        active=q[q.actual].attenuation.iloc[0]
        valid=q.attenuation.dropna()
        n_ge=(valid>=active-1.e-9).sum() if np.isfinite(active) else np.nan
        summary.append([*group,active,len(valid),n_ge,valid.min(),valid.median(),valid.max()])
    brief=pd.DataFrame(summary,columns=['predictor','outcome','design','RNA','observed_attenuation',
                                          'valid_of_128','ge_observed','minimum','median','maximum'])
    print(brief.round(4).to_string(index=False))
    tsv(perm,'rna_precision_relabel.tsv');tsv(brief,'rna_precision_summary.tsv')
    tsv(pd.DataFrame(reliabilities,columns=['predictor','term','variance_mean','cross_cov','reliability']),'rna_precision_terms.tsv')
if __name__=='__main__': main()
