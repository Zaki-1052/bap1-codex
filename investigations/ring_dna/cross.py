# investigations/ring_dna/cross.py
"""Reciprocal peak comparisons, with identical dyads for the cross-study estimates."""
from joint import *
from scipy.stats import t as student
from itertools import product

TRAN=['P12','adult','age_interaction','age_ctrl','age_mut']
GT=['gain','loss','other','none']


def model(indices):
    # Model one library mean per DNA pool, with sex and adult batch adjustment.
    meta=BIO.iloc[indices]
    z=np.column_stack([np.ones(8),meta.condition.eq('mutant'),meta.sex.eq('male')])
    if meta.stage.eq('adult').all():z=np.column_stack([z,meta.batch.eq(2)])
    inverse=np.linalg.inv(z.T@z)
    df=len(indices)-z.shape[1]
    return z,inverse,df


def age_estimates(y):
    assert y.shape[0]==16 and np.isfinite(y).all()
    fit=[]
    for j in (0,8):
        z,iv,df=model(np.arange(j,j+8))
        v=y[j:j+8].reshape(8,-1)
        beta=iv@z.T@v
        var=((v-z@beta)**2).sum(0)/df
        np.testing.assert_allclose(beta[1],v[4:].mean(0)-v[:4].mean(0),atol=1e-8)
        vals=[]
        for vec in [[0,1],[1,0],[1,1]]:
            # Covariate means enter marginal levels. They cancel from the genotype difference.
            s=np.array(vec+[.5*vec[0]]*(len(iv)-2))
            vals.append((s@beta,var*(s@iv@s),df))
        fit.append(vals)
    def compare(a,b):
        v=a[1]+b[1]
        d=a[1]**2/a[2]+b[1]**2/b[2]
        df=np.divide(v**2,d,out=np.zeros_like(v),where=d>0)
        return b[0]-a[0],v,df
    z=[fit[0][0],fit[1][0]]+[compare(fit[0][k],fit[1][k]) for k in range(3)]
    return dict(zip(TRAN,z))


def estimates(y):
    """Input shape (n region sets,16,3). All modifications in percentage points."""
    v=y.transpose(1,0,2)
    out={}
    for name,(beta,var,df) in age_estimates(v).items():
        se=np.sqrt(var)
        error=student.ppf(.975,df)*se
        for label,a in [(name,beta),(name+'_se',se),(name+'_lo',beta-error),(name+'_hi',beta+error)]:
            out[label]=a.reshape(-1,3)
    for i,name in enumerate(SAMPLES):out[name]=v[4*i:4*i+4].mean(0)
    np.testing.assert_allclose(out['age_ctrl'],out['adult_ctrl']-out['P12_ctrl'],atol=1e-7)
    np.testing.assert_allclose(out['age_mut'],out['adult_mut']-out['P12_mut'],atol=1e-7)
    np.testing.assert_allclose(out['adult']-out['P12'],out['age_interaction'],atol=1e-7)
    np.testing.assert_allclose(out['P12'],out['P12_mut']-out['P12_ctrl'],atol=1e-7)
    np.testing.assert_allclose(out['adult'],out['adult_mut']-out['adult_ctrl'],atol=1e-7)
    np.testing.assert_allclose(out['age_interaction'],out['age_mut']-out['age_ctrl'],atol=1e-7)
    for i in (0,1):out['batch'+str(i+1)]=v[12+i::2].mean(0)-v[8+i:12:2].mean(0)
    np.testing.assert_allclose(out['adult'],(out['batch1']+out['batch2'])/2,atol=1e-7)
    return out


def chromosome_means(chrom,data):
    """Omit one chromosome as a block. This is fixed-library genomic sensitivity."""
    j=pd.Categorical(chrom,categories=AUTO).codes
    assert np.all(j>=0)
    n=np.bincount(j,minlength=len(AUTO))
    m=np.zeros((len(AUTO),data.shape[1]))
    np.add.at(m,j,data)
    if np.max(n)==len(data):return np.full((2,data.shape[1]),np.nan)
    jk=(m.sum(0)-m)/(len(data)-n[:,None])
    h=student.ppf(.975,len(AUTO)-1)*np.sqrt((18/19)*np.sum((jk-jk.mean(0))**2,axis=0))
    return np.stack([data.mean(0)-h,data.mean(0)+h])


def contrasts(y,g):
    full=y[:,12:].mean(1)-y[:,8:12].mean(1)
    batch=[y[:,12+i::2].mean(1)-y[:,8+i:12:2].mean(1) for i in [0,1]]
    np.testing.assert_allclose(full,(batch[0]+batch[1])/2,atol=1e-6)
    out={}
    for j,mark in enumerate(FORMAT):out['adult_'+mark]=full[:,j]
    if g is not None:
        gg=g.reshape(-1,4,2).mean(2)
        for j,key in enumerate(GU_NAMES[1:],1):out[key]=gg[:,j]-gg[:,0]
        out['dN_vs_a2']=gg[:,3]-gg[:,2]
    return pd.DataFrame(out),batch


def fixed_sets(x):
    for panel,other in [('ring','ub'),('ub','ring')]:
        for d in GT[:3]:
            primary=x.panel.eq(panel)&x.direction.eq(d)
            yield dict(panel=panel,direction=d,within='any',stratum='all'),primary
            for a in GT:
                yield dict(panel=panel,direction=d,within=other,stratum=a),primary&x[other+'_direction'].eq(a)
            for a in ['ac','me3','atac']:
                for s in GT:
                    yield dict(panel=panel,direction=d,within=a,stratum=s),primary&x[a+'_direction'].eq(s)
            for key,select in [('high_support',(x.N_core>=3)&(x.N_flank>=6)),
                       ('island',x.cgi),('away',(x.tss_dist>2000)&~x.cgi),('no_6_8',~x.chrom.isin(['chr6','chr8'])),
                       ('active',x.peak_ctrl_ac),('not_active',~x.peak_ctrl_ac),('isolated',x.isolated),
                       ('control_poly',x.wt_poly),('control_biv',x.wt_biv)]:
                yield dict(panel=panel,direction=d,within='annotation',stratum=key),primary&select


def details(x,y,g,w):
    """Save point estimates behind the core scatter and feature contrasts."""
    q=x[['panel','row','chrom','center','direction','ub_direction','ring_direction','atac_direction','ac_direction','me3_direction',
         'cgi','tss_dist','N_core','gu_N_core']].copy()
    for j,k in enumerate(FORMAT):
        a=y[:,:,j].reshape(len(y),4,4)
        for i,z in enumerate(SAMPLES):q[k+'_'+z]=a[:,i].mean(1)
        for i,z in enumerate(['b1','b2']):q[k+'_'+z]=(a[:,3,i::2]-a[:,2,i::2]).mean(1)
        q[k+'_adult']=q[k+'_adult_mut']-q[k+'_adult_ctrl']
        q[k+'_early']=q[k+'_P12_mut']-q[k+'_P12_ctrl']
        q[k+'_delta_joint']=w[:,12:,j].mean(1)-w[:,8:12,j].mean(1)
    for j,k in enumerate(GU_NAMES):q['Gu_'+k]=g[:,2*j:2*j+2].mean(1)
    write(q,TAB/'peak_estimates.tsv.gz',float_format='%.9g')
    return q


def summary(x,lab,joint,gu,sets,stem):
    assays=[];headers=[];freq=[];chrom=[];external=[]
    for info,sel in sets:
        ix=np.flatnonzero(sel)
        for name,y,z in [('lab',lab,None),('joint',joint,gu)]:
            for j,region in enumerate([*REGIONS,'core_minus_flank']):
                if j==4:
                    v=y[ix,0]-y[ix,2]
                    u=z[ix,0]-z[ix,2] if z is not None else None
                else:
                    v=y[ix,j]
                    u=z[ix,j] if z is not None else None
                ok=np.isfinite(v).all(axis=(1,2))
                if u is not None:assert np.array_equal(ok,np.isfinite(u).all(1))
                if region=='outer':ok&=x.clean5.to_numpy()[ix]
                if not ok.any():continue
                v=v[ok]
                if u is not None:u=u[ok]
                meta=x.iloc[ix[ok]]
                header=dict(**info,support=name,region=region,n=len(v),n_initial=len(ix),n_chr=meta.chrom.nunique())
                assays.append(v.mean(0))
                headers.append(header)
                d,(b1,b2)=contrasts(v,u)
                low,high=chromosome_means(meta.chrom,d.to_numpy())
                for k,field in enumerate(d):
                    t=d[field].to_numpy()
                    row=dict(**header,measure=field,mean=t.mean(),median=np.median(t),chr_lo=low[k],chr_hi=high[k],
                             q10=np.quantile(t,.10),q90=np.quantile(t,.90))
                    if k<3:
                        row.update(negative_both=int(((b1[:,k]<-1e-6)&(b2[:,k]<-1e-6)).sum()),
                                positive_both=int(((b1[:,k]>1e-6)&(b2[:,k]>1e-6)).sum()))
                    for cutoff in [0,5,10,20]:
                        row[f'up{cutoff}']=(t>cutoff+1e-6).sum()
                        row[f'down{cutoff}']=(t<-cutoff-1e-6).sum()
                        if k<3 and cutoff>0:
                            row[f'down_both_{cutoff}']=int(((b1[:,k]<-cutoff)&(b2[:,k]<-cutoff)).sum())
                            row[f'up_both_{cutoff}']=int(((b1[:,k]>cutoff)&(b2[:,k]>cutoff)).sum())
                    freq.append(row)
                if u is None:continue
                means=u.mean(axis=0)
                bases=means.reshape(4,2).mean(1)
                gt=dict(zip(GU_NAMES,bases))
                for j2,key in enumerate(GU_NAMES[1:],1):
                    pair=means[2*j2:2*j2+2,None]-means[None,:2]
                    gt['delta_'+key]=pair.mean()
                    gt['min_pair_'+key]=pair.min()
                    gt['max_pair_'+key]=pair.max()
                    assert np.isclose(gt['delta_'+key],d[key].mean(),atol=1e-6)
                external.append(dict(**header,**gt,**dict(zip(GU,means))))
    matrix=np.stack(assays)
    results=estimates(matrix)
    rows=[]
    for i,k in enumerate(headers):
        for j,m in enumerate(FORMAT):
            rows.append(dict(**k,mark=m,**{name:value[i,j] for name,value in results.items()},
                             **dict(zip(BIO.sample_id,matrix[i,:,j]))))
    for label,records in [('lab',rows),('frequency',freq),('gu',external)]:
        write(pd.DataFrame(records),TAB/f'{stem}_{label}.tsv.gz',float_format='%.9g')
    return pd.DataFrame(rows),pd.DataFrame(freq),pd.DataFrame(external)


if __name__=='__main__':
    x,v,q,g=read_set()
    r=details(x,v[:,0],g[:,0],q[:,0])
    lab,freq,gu=summary(x,v,q,g,fixed_sets(x),'cross')
    main=lab.query("region=='core' and support=='lab' and mark=='total' and within in ['any','ub','ring']")
    print(main[['panel','direction','within','stratum','n','P12_ctrl','adult_ctrl','age_ctrl','age_mut','P12','adult','adult_lo','adult_hi','batch1','batch2']].round(2).to_string(index=False))
    print(gu.query("region=='core' and within in ['any','ub','ring']")[['panel','direction','within','stratum','n','WT','delta_a1','delta_a2','delta_dN']].round(2).to_string(index=False))
