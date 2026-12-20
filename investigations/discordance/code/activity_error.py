# investigations/discordance/code/activity_error.py
"""Estimate covariance from separate dates. Incompatible latent models stay in the output."""
import numpy as np
import pandas as pd
from scipy.linalg import pinvh
from activity_inputs import TAB, bins, design, elements, manifest

BASE=['log_nref','fraction_covered','log_genes_bp','log_islands_bp','log_ntss','gc_frac',
      'cac_number','cac_coverage','cc_number']
OTHER=['P13_meanpc','P13_change','adult_meanpc','adult_change','adult_k36me2_meanrank',
       'adult_k36me2_response','P12_k27_raw','P12_k27_level','adult_k27_raw','adult_k27_level',
       'adult_k4_raw','adult_k4_level','adult_z_meanrank','adult_z_response',
       'adult_ring_raw','adult_ring_level','p12_exp','p12_delta']
FEATURES=['U','u','A','a','O','R']
METRICS=['slope','partial_r','delta','variance_x','covariance','std_effect']
AUTOS=[f'chr{i}' for i in range(1,20)]


def residual_covariances(other,marks,y,chrom):
    """Linear adjustment is refit for each chromosome omission with moment sums."""
    z=other.to_numpy('f8')
    z=z-z.mean(0)
    z=z[:,z.std(0)>1e-10]
    z=np.column_stack((np.ones(len(z)),z/z.std(0)))
    w=np.column_stack([marks,y])
    full=np.column_stack([z,w])
    assert np.isfinite(full).all()
    k=z.shape[1]
    def project(g):
        s=g[k:,k:]-g[k:,:k]@pinvh(g[:k,:k],rtol=1e-11)@g[:k,k:]
        return .5*(s+s.T)/g[0,0]
    if set(chrom)!=set(AUTOS):
        raise ValueError('A study subset lost an autosome.')
    pieces=[]
    for c in AUTOS:
        a=full[np.asarray(chrom==c)]
        pieces.append(a.T@a)
    tot=np.sum(pieces,axis=0)
    score=project(tot)
    # Check the fast path with a direct least-squares projection rather than moments.
    residual=w-z@np.linalg.lstsq(z,w,rcond=None)[0]
    np.testing.assert_allclose(score,residual.T@residual/len(w),atol=1.e-8)
    return {'all':score,**{c:project(tot-g) for c,g in zip(AUTOS,pieces,strict=True)}},residual


def operators(ix,names,drop=None):
    lab,day,pair=map(np.asarray,zip(*ix))
    good=day!=drop
    assign=(np.array(names)[:,None]==lab)&good
    n=assign.sum(axis=1)
    if n.min()<2:
        raise ValueError('At least two replicate measurements required for every corrected variable.')
    average=assign/n[:,None]
    # Only the optional RNA pair version allows different pairs on the same day.
    rna=np.char.endswith(np.char.replace(lab,'_L',''),'R')
    cross=(day[:,None]!=day[None,:])|(rna[:,None]&rna[None,:]&(pair[:,None]!=pair[None,:]))
    overlap=average@cross@average.T
    assert np.all(overlap>0)
    return average,cross,overlap


def covariance_sets(gram,ix,names,drop=None):
    n=len(ix)
    m,cross,frac=operators(ix,names,drop)
    s=gram[:n,:n]
    obs=m@s@m.T
    repeat=m@(cross*s)@m.T/frac
    np.testing.assert_allclose(repeat,repeat.T,atol=1.e-12)
    # Keep the full variance of the measured U terms in the activity-only correction.
    # Cross-mark moments still exclude shared dates.
    u=np.isin(names,['U','U_L','u','u_L'])
    activity=np.where(u[:,None]&u[None,:],obs,repeat)
    return dict(observed=obs,halfway=.5*(obs+repeat),activity=activity,repeat=repeat),m@gram[:n,n:],np.diag(gram[n:,n:])


def fit(cov,xy,vy,names):
    """Return the conditional Pearson association, unscaled slope and increment in residual R²."""
    var=np.diag(cov)
    val=dict(min_eigen=np.nan,condition=np.nan,valid=False)
    if np.any(var<=0) or vy<=0:
        return val,{}
    sd=np.sqrt(np.r_[var,vy])
    joint=np.block([[cov,xy[:,None]],[xy[None,:],np.array([[vy]])]])
    eig=np.linalg.eigvalsh(joint/np.outer(sd,sd))
    val.update(min_eigen=eig.min())
    if eig.min()<=1e-8:
        return val,{}
    precision=np.linalg.inv(joint)
    common=1/(precision[-1,-1]*vy)
    val.update(valid=True,condition=eig.max()/eig.min(),r2=1-common)
    terms={}
    for i,key in enumerate(names):
        if key.endswith('_L'):
            continue
        # Covariance after removing all columns except this term and the response.
        p=precision[np.ix_([i,-1],[i,-1])]
        s=np.linalg.inv(p)
        beta=s[0,1]/s[0,0]
        terms[key]=dict(slope=beta,partial_r=s[0,1]/np.sqrt(s[0,0]*s[1,1]),
                        delta=s[0,1]**2/(s[0,0]*vy),variance_x=s[0,0],covariance=s[0,1],
                        std_effect=beta*np.sqrt(s[0,0]))
    return val,terms


def direct_checks(residual,marks,names,y,expected):
    """Refit measured means, and explicitly average all distinct-day cross-products."""
    op,cross,_=operators(marks.columns,names)
    n=marks.shape[1]
    x=residual[:,:n]@op.T
    b=residual[:,n:]
    repeat=expected['repeat']
    coef=np.linalg.lstsq(x,b,rcond=None)[0]
    observed=expected['observed']
    np.testing.assert_allclose(np.linalg.solve(observed,x.T@b/len(x)),coef,atol=1e-8)
    s=residual[:,:n].T@residual[:,:n]/len(x)
    for i in range(len(names)):
        for j in range(len(names)):
            vals=[s[k,g] for k in np.flatnonzero(op[i]) for g in np.flatnonzero(op[j]) if cross[k,g]]
            np.testing.assert_allclose(np.mean(vals),repeat[i,j],atol=1e-10)
    # Directly residualize on all predictors except U and compare independently.
    j=names.index('U')
    z=np.delete(x,j,axis=1)
    u=x[:,j]-z@np.linalg.lstsq(z,x[:,j],rcond=None)[0]
    v=b-z@np.linalg.lstsq(z,b,rcond=None)[0]
    for k in range(y.shape[1]):
        est=fit(observed,x.T@b[:,k]/len(x),b[:,k]@b[:,k]/len(x),names)[1]['U']
        np.testing.assert_allclose([u@v[:,k]/(u@u),np.corrcoef(u,v[:,k])[0,1]],
                                   [est['slope'],est['partial_r']],atol=1e-8)


def estimate(label,d,records,y,z,keys,location=False,mid=True,rna_pairs=False,drop=False):
    marks=design(records,'mid' if mid else 'control',rna_pairs)
    use=keys+[k+'_L' for k in keys]
    marks=marks.loc[:,marks.columns.get_level_values(0).isin(use)]
    assert d.index.equals(marks.index) and d.index.equals(z.index) and d.index.equals(y.index)
    if location:
        groups=[d.chrom,d.start//1_000_000]
        marks=marks-marks.groupby(groups).transform('mean')
        y=y-y.groupby(groups).transform('mean')
        z=z-z.groupby(groups).transform('mean')
    grams,residual=residual_covariances(z,marks,y,d.chrom)
    errors=[]
    cor=[]
    notes=[]
    variants=[]
    if drop:
        possible=sorted(set(marks.columns.get_level_values(1)))
        for day in possible:
            kept=marks.columns[marks.columns.get_level_values(1)!=day]
            freq=kept.get_level_values(0).value_counts()
            if len(freq)==len(use) and freq.min()>=2:
                variants.append(day)
    for omit,mat in list(grams.items())+[(day,grams['all']) for day in variants]:
        fits,xy,vy=covariance_sets(mat,marks.columns,use,omit if omit in variants else None)
        if omit=='all':
            direct_checks(residual,marks,use,y,fits)
            for i,key in enumerate(use):
                a,b=fits['observed'][i,i],fits['repeat'][i,i]
                notes.append([label,key,a,b,b/a])
            for method in ('observed','repeat'):
                for i,key in enumerate(use):
                    for j,other_key in enumerate(use):
                        cor.append([label,method,key,other_key,fits[method][i,j]])
                    for j,other_key in enumerate(y):
                        cor.append([label,method,key,other_key,xy[i,j]])
                for j,other_key in enumerate(y):
                    cor.append([label,method,other_key,other_key,vy[j]])
        for method,cov in fits.items():
            for j,target in enumerate(y):
                meta,t=fit(cov,xy[:,j],vy[j],use)
                for key in keys:
                    errors.append(dict(model=label,n=len(y),omit=omit,method=method,target=target,term=key,
                                       **meta,**t.get(key,{})))
    print(label,len(y),'dates omitted separately',variants,flush=True)
    return errors,cor,notes


def regional():
    d,blocks,y=bins()
    for label in ['grid','control','adult','within','rich','neighbors','broad','rna_pairs','extra','cac']:
        ix=np.ones(len(d),dtype=bool)
        cov=BASE.copy()
        terms=FEATURES.copy()
        if label=='adult':
            terms=['U','A','O','R']
        if label in ['extra','broad','cac']:
            cov+=OTHER
        if label in ['neighbors','broad']:
            terms+=['nbA','nba','nbO','nbR']
            ix=d.neighbors>=4
        if label=='rich':
            ix=d.cov_count>=500
        if label=='within':
            ix=d.groupby(['chrom','mb']).start.transform('size')>=20
        if label=='cac':
            cov+=['all_CAC_diff']
        q=d.loc[ix].reset_index(drop=True)
        feats={k:x[ix] for k,x in blocks.items() if k[0] in terms}
        out=y.loc[ix].reset_index(drop=True)
        if label=='cac':
            out=out.drop(columns=['CAC'])
        yield estimate(label,q,feats,out,q[cov],terms,location=label=='within',mid=label!='control',
                       rna_pairs=label=='rna_pairs',drop=label in ['grid','extra','rna_pairs'])
    for held in [1,2]:
        x=d[BASE+OTHER].copy()
        for a in ['adult_T_ctrl','adult_H_ctrl','P12_T_ctrl','P12_H_ctrl']:
            x[a]=d[a+str(3-held)]
            x[a+'_sq']=x[a]**2
        out=y[[f'batch{held}']]
        yield estimate(f'grid_B{held}',d,blocks,out,x,FEATURES)


def fine():
    d,records,out,z,adj=elements()
    terms=['U','A','O']
    for label in ['peak','peak_ctrl','peak_both_ages','distal','peak_pair1','peak_pair2']:
        ix=d.distal if label=='distal' else np.ones(len(d),dtype=bool)
        extra=z.copy()
        cols=[k for k in out if not k.startswith('batch')]
        if label.startswith('peak_pair'):
            held=int(label[-1])
            cols=[f'batch{held}_{k}' for k in ('core','mid','outer','shape')]
            other=adj[[k for k in adj if k[1]==str(3-held)]]
            extra=extra.join(other)
        keys=terms+['u','a'] if label=='peak_both_ages' else terms
        q=d.loc[ix].reset_index(drop=True)
        feat={k:x[ix] for k,x in records.items()}
        yield estimate(label,q,feat,out.loc[ix,cols].reset_index(drop=True),
                       extra.loc[ix].reset_index(drop=True),keys,mid=label!='peak_ctrl',drop=label=='peak')


def main():
    results=[]; cross=[]; rel=[]
    for groups in (regional(),fine()):
        for records,mom,signal in groups:
            results.extend(records)
            cross.extend(mom)
            rel.extend(signal)
    f=pd.DataFrame(results)
    f.to_csv(TAB/'activity_error.tsv.gz',index=False,sep='\t',na_rep='NA')
    pd.DataFrame(cross,columns=['model','method','a','b','moment']).to_csv(
        TAB/'activity_moments.tsv.gz',index=False,sep='\t')
    rd=pd.DataFrame(rel,columns=['model','term','observed','repeat','ratio'])
    rd.to_csv(TAB/'activity_variances.tsv',index=False,sep='\t')
    manifest().to_csv(TAB/'activity_files.tsv',index=False,sep='\t')
    summaries=[]
    for labels,sub in f.groupby(['model','method','target','term']):
        row=sub.loc[sub.omit=='all'].iloc[0].copy()
        reps=sub[sub.omit.isin(AUTOS)]
        assert len(reps)==19
        other=sub[~sub.omit.isin(AUTOS+['all'])]
        row['genome_ok']=reps.valid.sum()
        row['datetests']=len(other)
        row['date_ok']=other.valid.sum()
        for a in METRICS:
            half=2.100922*np.sqrt(18.)*reps[a].std(ddof=0) if reps.valid.all() else np.nan
            row[a+'_lo']=row[a]-half
            row[a+'_hi']=row[a]+half
            if len(other) and other.valid.all():
                row[a+'_date_min']=other[a].min()
                row[a+'_date_max']=other[a].max()
        summaries.append(row)
    q=pd.DataFrame(summaries).drop(columns='omit')
    q.to_csv(TAB/'activity_summary.tsv',sep='\t',index=False,na_rep='NA')
    print('Invalid central estimates per method:')
    print(q.drop_duplicates(['model','method','target']).query('~valid').groupby('method').size())
    print('Adult ubiquitin on totals/variants:')
    rows=q[(q.term=='U')&~q.target.str.startswith(('CAC_','CC_'))]
    print(rows.pivot_table(index=['model','target'],columns='method',values='partial_r',dropna=True).round(4))
    print(q.query('model=="grid" and method=="repeat"')[['term','target','partial_r','delta','slope','slope_lo','slope_hi']].round(4).to_string(index=False))
    print(rd.query('model in ("grid","peak")').round(4))
    print('All direct coefficient, correlation and repeat covariance checks passed.')


if __name__=='__main__':
    main()
