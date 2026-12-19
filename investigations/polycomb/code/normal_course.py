# investigations/polycomb/code/normal_course.py
"""Compare an external normal H3K27me1 age contrast with the adult Bap1 comparison.

The symmetric cross-replicate projection is an error sensitivity. It assumes
independent replicate errors and can be undefined when the signal is weak.
"""
import numpy as np
import pandas as pd
from scipy.stats import rankdata

from coding_contrasts import fixed_data
from coding_joint import interval
from helpers import AUTO,TAB,read,write
from me1_forecast import signals
from me1_within import design,delta,uncertainty
from methyl_groups import preparation

AGENTS=['normal','me1','early','adult']
KIND=['density','half','rank']
SUBSETS=['all','expressed','short','long','all_long','interior','sites']
BASE={'density':'log2(fragments per kb per million + 0.025), sites log2(CPM + 0.25)',
      'half':'log2((fragments + 0.5) per kb per million), sites log2((fragments + 0.5) per million)',
      'rank':'within-sample percentile rank of density, before gene centering'}


def sources(which):
    data={};meta={}
    if which=='sites':
        d,_,_=preparation()
        for assay in AGENTS:
            source,n,r=signals(d,assay,'map30')
            s=read(TAB/f'coding_{assay}_libraries.tsv')
            assert source.key.equals(s.key) and source.sha256.equals(s.sha256)
            np.testing.assert_allclose(n*1.e6/s.map30.to_numpy(),r,atol=1.e-9)
            data[assay]=(n,r)
            meta[assay]=s
    elif which=='genes':
        d=read(TAB/'coding_methyl_forms.tsv.gz')
        auxiliary=read(TAB/'me1_predictor_basis.tsv.gz')
        assert d[['id','retained_bp']].equals(auxiliary[['id','retained_bp']])
        d=pd.concat([d,auxiliary[['GC','CG','hidden','unresolved']]],axis=1)
        assert d.columns.is_unique and d.id.is_unique and len(d)==17936
        for assay in AGENTS:
            records,s=fixed_data(assay)
            q=records[(records['mode']=='map30')&(records.scope=='coding')].set_index('id').loc[d.id]
            np.testing.assert_array_equal(q.bp,d.retained_bp)
            n=q[s.key].to_numpy(dtype=float)
            r=n*1.e9/d.retained_bp.to_numpy()[:,None]/s.map30.to_numpy()[None,:]
            data[assay]=(n,r)
            meta[assay]=s
    else:
        assert which=='blocks'
        d=read(TAB/'me1_blocks_positions.tsv.gz')
        for assay in AGENTS:
            s=read(TAB/f'coding_{assay}_libraries.tsv')
            x=read(TAB/f'me1_blocks_{assay}_counts.tsv.gz')
            q=x[x['mode']=='map30'].reset_index(drop=True)
            assert q[['id','block','bp']].equals(d[['id','block','bp']])
            n=q[s.key].to_numpy(dtype=float)
            r=n*1.e9/d.bp.to_numpy()[:,None]/s.map30.to_numpy()[None,:]
            data[assay]=(n,r)
            meta[assay]=s
    assert meta['normal'].condition.tolist()==['P12']*2+['P94']*2
    assert meta['normal'].rep.tolist()==[1,2,1,2] and meta['normal'].sex.eq('male').all()
    for label in AGENTS[1:]:
        assert meta[label].condition.tolist()==['ctrl']*4+['mut']*4
        assert meta[label].rep.tolist()==[1,2,3,4]*2
    assert meta['me1'].age.tolist()==['P63','P63','P78','P78']*2
    assert set(meta['normal'].key).isdisjoint(meta['me1'].key)
    assert set(meta['normal'].collection).isdisjoint(meta['me1'].collection)
    return d,data,meta


def population(d,which):
    if which in ['sites','interior']:
        if which=='sites':
            return np.ones(len(d),bool)
        n=d.groupby('id').internal.transform('sum')
        return (d.expressed&d.internal&n.ge(2)).to_numpy()
    expr=d.expressed
    long=d.gene_bp.ge(100000)
    groups={'all':d.eligible,'expressed':expr,'short':expr&~long,'long':expr&long,'all_long':long}
    return groups[which].to_numpy()


def levels(d,which,mode,n,v,s):
    if mode=='density':
        y=np.log2(v+(.25 if which=='sites' else .025))
    elif mode=='rank':
        y=(rankdata(v,method='average',axis=0)-.5)/len(v)
    else:
        assert mode=='half'
        if which=='sites':
            y=np.log2((n+.5)*1.e6/s['map30'].to_numpy()[None,:])
        else:
            width=d.bp if which=='interior' else d.retained_bp
            y=np.log2((n+.5)*1.e9/width.to_numpy()[:,None]/s['map30'].to_numpy()[None,:])
    if which=='interior':
        z=pd.DataFrame(y)
        y=y-z.groupby(d.id).transform('mean').to_numpy()
    assert np.isfinite(y).all()
    return y


def table(which,mode,raw):
    original,data,meta=raw
    keep=population(original,which)
    d=original[keep].reset_index(drop=True)
    if which=='interior':
        w=1./d.groupby('id').block.transform('size').to_numpy()
        assert len(d)==11509 and d.id.nunique()==1451
    else:
        w=np.ones(len(d))
    assert set(d.chrom)==set(AUTO)
    x={}
    for label in AGENTS:
        n,v=data[label]
        x[label]=levels(d,which,mode,n[keep],v[keep],meta[label])
    return d,w/w.sum(),x,meta


def covariances(d,w,values):
    # Evaluate the same weighted covariance over all records and with each
    # chromosome left out. Within-gene means are unaffected by omission.
    for omit in ['none',*AUTO]:
        weight=w*d.chrom.ne(omit).to_numpy()
        weight=weight/weight.sum()
        y=values-weight@values
        v=y.T@(weight[:,None]*y)
        np.testing.assert_allclose(v,v.T,atol=1.e-11)
        yield omit,v


def project(v,reverse):
    # The two columns are normal age change and P94 level. Each pair
    # uses one observation per age. Exchange the two P94 labels in the
    # second calculation to check sensitivity to arbitrary indexing.
    i,j=(2,3) if not reverse else (3,2)
    a=np.eye(len(v))[:,[i,i]]
    b=np.eye(len(v))[:,[j,j]]
    a[0,0]=-1.;b[1,0]=-1.
    # Repeated fancy indexing is above to form separate age and endpoint
    # columns. Only the age columns have the P12 term subtracted.
    average=.5*(a+b)
    cross=a.T@v@b
    symmetric=(cross+cross.T)*.5
    naive=average.T@v@average
    numerator=average.T@v[:,4:]
    out={};diagnostic=[]
    for method,den in [('observed',naive),('cross',symmetric)]:
        val=np.linalg.eigvalsh(den)
        corr=cross[0,0]/np.sqrt((a[:,0]@v@a[:,0])*(b[:,0]@v@b[:,0]))
        c=den[0,1]/np.sqrt(np.prod(np.diag(den))) if np.all(np.diag(den)>0) else np.nan
        rank=(1+abs(c))/(1-abs(c)) if np.isfinite(c) and abs(c)<1 else np.inf
        normal=dict(method=method,var_D=den[0,0],var_L=den[1,1],cov_DL=den[0,1],
                  cross_repeat=corr,age_endpoint_cor=c,condition_scaled=rank,
                  min_eigen=val.min(),age_valid=den[0,0]>1.e-10,
                  adjusted_valid=val.min()>1.e-10 and rank<100.)
        diagnostic.append(normal)
        if normal['age_valid']:
            out[method,'age']=numerator[0]/den[0,0]
        if normal['adjusted_valid']:
            alpha,beta=np.linalg.solve(den,numerator)
            out[method,'age_at_fixed_adult']=alpha
            out[method,'adult_at_fixed_age']=beta
    return out,diagnostic


def evaluate(which,mode,d,w,x,meta):
    normal=x['normal'];outcome=x['me1']
    values=np.column_stack([normal,outcome])
    contrast=design(meta['me1'])
    assignment=[]
    direct=[]
    breakdown=[]
    lib=[]
    retained=[];missing=[]
    for reverse in [False,True]:
        key=dict(population=which,mode=mode,assignment='exchanged' if reverse else 'ordered',
                 n=len(d),n_units=d.id.nunique() if which!='sites' else len(d))
        results={}
        for omit,covariance in covariances(d,w,values):
            slopes,checks=project(covariance,reverse)
            results[omit]=slopes
            for entry in checks:
                breakdown.append(dict(**key,omit=omit,**entry))
            for (method,field),coef in slopes.items():
                retained.append(dict(**key,omit=omit,method=method,term=field,estimate=delta(coef)))
            if omit=='none':
                # The projected age contrast reduces to a weighted OLS
                # calculation when using the observed full-data matrix.
                D=delta(normal)
                late=normal[:,2:].mean(axis=1)
                matrix=np.column_stack([np.ones(len(d)),D,late])
                for j,terms in [(2,['age']),(3,['age_at_fixed_adult','adult_at_fixed_age'])]:
                    a=np.sqrt(w)
                    coefficients=np.linalg.lstsq(matrix[:,:j]*a[:,None],outcome*a[:,None],rcond=None)[0]
                    for col,field in enumerate(terms,1):
                        if ('observed',field) in slopes:
                            np.testing.assert_allclose(coefficients[col],slopes['observed',field],atol=1.e-9)
                association=np.corrcoef(D,delta(outcome))[0,1]
                # Weighted correlation, with the same equal-gene weights
                # as the mean of slopes in the full comparison.
                h=D-w@D
                z=delta(outcome);t=z-w@z
                rho=w@(h*t)/np.sqrt((w@(h*h))*(w@(t*t)))
                if which!='interior':
                    np.testing.assert_allclose(association,rho,atol=1.e-10)
                direct.append(dict(**key,corr=rho,sd_normal=np.sqrt(w@(h*h)),sd_genotype=np.sqrt(w@(t*t))))
        for method in ['observed','cross']:
            for field in ['age','age_at_fixed_adult','adult_at_fixed_age']:
                stamp=dict(**key,method=method,term=field)
                label=(method,field)
                if any(label not in value for value in results.values()):
                    missing.append(dict(**stamp,unsupported=','.join(k for k,a in results.items() if label not in a)))
                    continue
                v=results['none'][label]
                fit=contrast(v)
                margin=uncertainty(fit)
                center=fit['estimate']
                omitted=np.array([delta(results[k][label]) for k in AUTO])
                lo,hi=interval(center,omitted)
                assignment.append(dict(**stamp,**fit,low=center-margin,high=center+margin,chr_low=lo,
                           chr_high=hi,min_omission=omitted.min(),max_omission=omitted.max(),
                           P63=(v[4:6]-v[:2]).mean(),P78=(v[6:]-v[2:4]).mean()))
                lib.append(pd.DataFrame(dict(sample=meta['me1'].key,condition=meta['me1'].condition,
                     collection=meta['me1'].collection,sex=meta['me1'].sex,coefficient=v)).assign(**stamp))
    return assignment,direct,breakdown,lib,retained,missing


def run():
    outputs=[[] for _ in range(6)]
    records=[];samples=[]
    for reference,studies in [('genes',SUBSETS[:5]),('blocks',['interior']),('sites',['sites'])]:
        raw=sources(reference)
        for key in studies:
            for mode in KIND:
                d,w,x,meta=table(key,mode,raw)
                estimates=evaluate(key,mode,d,w,x,meta)
                for index,added in enumerate(estimates):
                    outputs[index].extend(added)
                if mode=='density':
                    labels=['landmark','chrom','center'] if key=='sites' else ['id','chrom','block'] if key=='interior' else ['id','chrom']
                    result=d[labels].copy()
                    result['population']=key;result['weight']=w
                    for mark,y in x.items():
                        result['change_'+mark]=delta(y)
                        result['initial_'+mark]=y[:,:y.shape[1]//2].mean(axis=1)
                    records.append(result)
            print(reference,key,len(d),'completed',flush=True)
        if reference=='genes':
            for key,s in raw[2].items():
                samples.append(s[['key','condition','age','sex','rep','collection','map30']].assign(mark=key))
    estimates,corr,diagnostics,lib,held,miss=outputs
    invalid=pd.DataFrame(miss) if miss else pd.DataFrame(columns=['population','mode','assignment','method','term','unsupported'])
    for k,tab in [('effects.tsv',pd.DataFrame(estimates)),('correlation.tsv',pd.DataFrame(corr)),
        ('diagnostics.tsv',pd.DataFrame(diagnostics)),('omissions.tsv.gz',pd.DataFrame(held)),
        ('unsupported.tsv',invalid),('samples.tsv.gz',pd.concat(lib,ignore_index=True)),
        ('sources.tsv',pd.concat(samples,ignore_index=True)),('sites.tsv.gz',pd.concat(records,ignore_index=True))]:
        write(tab,TAB/('normal_course_'+k))
    out=pd.DataFrame(estimates)
    print('Unsupported projections',len(invalid))
    print(out[(out.assignment=='ordered')&(out['mode']=='density')&(out.term!='adult_at_fixed_age')][
               ['population','method','term','estimate','low','high','chr_low','chr_high','P63','P78']].round(4).to_string(index=False))


if __name__=='__main__':
    run()
