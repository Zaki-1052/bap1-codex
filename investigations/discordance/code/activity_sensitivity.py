# investigations/discordance/code/activity_sensitivity.py
"""Diagnose cross-date incompatibilities and separate whole peaks from flanking activity."""
from activity_error import (residual_covariances, covariance_sets, fit, BASE, OTHER, FEATURES,
                            AUTOS, design, bins, elements, np, pd, TAB)
from activity_inputs import table, chromatin, metadata, neighbor, manifest, BANDS, GRID

RECORDS=[]
VAR=[]
DIAG=[]
PATH=[]


def assay_atac(m,measurements):
    """Twice-centered ATAC libraries per collection and genotype, at all requested bands."""
    t=m[m.arm.eq('adult_atac')]
    assert t.groupby('collection').size().tolist()==[4,6]
    v={}
    for k,mat in measurements.items():
        v[k]=np.log2((mat[t.index].to_numpy(float)+.5)*1e6/t.lib.to_numpy())
    return t,v


def within_day(t,v,keys):
    """Contrasts of individual ATAC libraries estimating error *conditional* on dates.

    Multiply sample scatter by 1/(n*(n-1)) for noise variance of each cell mean.
    Library weights are +/-0.5 for genotype change and 0.25 for midpoint level.
    """
    names=[]; cols=[]; groups=[]
    for (day,gt),g in t.groupby(['collection','gt']):
        ix=t.index.get_indexer(g.index)
        assert len(ix)>=2
        cells=[]
        for k in keys:
            a=v[k][:,ix]
            cells.append((a-a.mean(1,keepdims=True))/np.sqrt(len(ix)*(len(ix)-1)))
        for j in range(len(ix)):
            names.extend([f'{day}_{gt}_{j}_{k}' for k in keys])
            cols.append(np.column_stack([c[:,j] for c in cells]))
            groups.append(1 if gt=='mut' else -1)
    return pd.DataFrame(np.column_stack(cols),columns=names),groups


def measure(blocks,keys):
    x=design({k:a for k,a in blocks.items() if k[0] in keys})
    names=keys+[k+'_L' for k in keys]
    return x,names


def difference_cov(g,n_out,p,groups):
    s=g[n_out:,n_out:]
    assert s.shape==(p*len(groups),)*2
    ans=np.zeros((p*2,p*2))
    for i,sign in enumerate(groups):
        weigh=np.vstack([sign*.5*np.eye(p),.25*np.eye(p)])
        ans+=weigh@s[i*p:i*p+p,i*p:i*p+p]@weigh.T
    return ans


def analyze(tag,d,blocks,y,z,keys,atac,within=False):
    x,names=measure(blocks,keys)
    t,v=atac
    keys_o=[a for a in keys if a.endswith('O')]
    o=[names.index(k) for k in keys_o+[k+'_L' for k in keys_o]]
    ix=np.ix_(o,o)
    err,groups=within_day(t,v,keys_o)
    b=y.join(err)
    if within:
        mb=[d.chrom,d.start//1000000]
        x=x-x.groupby(mb).transform('mean')
        b=b-b.groupby(mb).transform('mean')
        z=z-z.groupby(mb).transform('mean')
    grams,resid=residual_covariances(z,x,b,d.chrom)
    m=len(y.columns)
    n=x.shape[1]
    for omit,g in grams.items():
        models,xy,vy=covariance_sets(g,x.columns,names)
        obs=models['observed']
        repeat=models['repeat']
        noise=difference_cov(g,n+m,len(keys_o),groups)
        day=repeat.copy()
        day[ix]=obs[ix]-noise
        keep=repeat.copy()
        keep[ix]=obs[ix]
        if omit=='all':
            # Recompute between-collection ATAC disagreement from residuals.
            first=x.columns.get_level_values(0)==keys_o[0]
            v0,v1=resid[:,:n][:,first].T
            j=o[0]
            np.testing.assert_allclose(np.mean((v0-v1)**2)/4,obs[j,j]-repeat[j,j],atol=1e-10)
            for k,j in enumerate(o):
                VAR.append([tag,names[j],obs[j,j],repeat[j,j],noise[k,k],day[j,j],day[j,j]-repeat[j,j]])
            for model,a in [('observed',obs),('repeat',repeat),('ATAC_dates',day)]:
                sd=np.sqrt(np.maximum(0,np.diag(a)))
                if np.min(sd)==0:
                    DIAG.append([tag,model,'negative variance',np.nan,np.nan,np.nan])
                    continue
                r=a/np.outer(sd,sd)
                eig,w=np.linalg.eigh(r)
                for j,name in enumerate(names):
                    drop=np.delete(np.delete(r,j,axis=0),j,axis=1)
                    DIAG.append([tag,model,name,eig.min(),w[j,0],np.linalg.eigvalsh(drop).min()])
            for factor in np.arange(21)/20:
                a=repeat+factor*(day-repeat)
                for i,target in enumerate(y):
                    info,pars=fit(a,xy[:,i],vy[i],names)
                    PATH.append(dict(model=tag,frac=factor,target=target,**info,**pars.get('U',{})))
        for method,cov in [('measured',obs),('repeat',repeat),('ATAC_dates',day),('ATAC_observed',keep)]:
            for i,target in enumerate(y):
                meta,t0=fit(cov,xy[:,i],vy[i],names)
                for term in keys:
                    RECORDS.append(dict(model=tag,method=method,n=len(d),omit=omit,target=target,term=term,
                        **meta,**t0.get(term,{})))
    print('finished',tag,len(d),flush=True)


def region_study():
    d,b,y=bins()
    m=metadata()
    mat=d[GRID].merge(table(TAB/'grid_counts.parquet'),on=GRID,how='left',validate='one_to_one')
    t,v=assay_atac(m,{'O':mat})
    # The neighbor function expects two columns per measurement.
    pairs={('O','main',str(i)):v['O'][:,i:i+2] for i in range(0,len(t),2)}
    a,counts=neighbor(pairs,d)
    assert np.array_equal(counts,d.neighbors)
    v['nbO']=np.column_stack(list(a.values()))
    assert v['nbO'].shape==v['O'].shape
    for (name,day,_),mat_day in b.items():
        if name=='nbO':
            for i,gt in enumerate(['ctrl','mut']):
                take=(t['gt']==gt)&(t.collection==day)
                np.testing.assert_allclose(v['nbO'][:,take].mean(1),mat_day[:,i],atol=1e-9)
    for label in ['grid','extra','neighbors','broad','within','rich']:
        keys=FEATURES.copy()
        use=BASE.copy()
        ix=np.ones(len(d),bool)
        if label in ['extra','broad']:
            use+=OTHER
        if label in ['neighbors','broad']:
            keys+=['nbA','nba','nbO','nbR']
            ix=d.neighbors.ge(4)
        if label=='within':
            ix=d.groupby(['chrom','mb']).start.transform('size')>=20
        if label=='rich':
            ix=d.cov_count>=500
        obs=d.loc[ix].reset_index(drop=True)
        z=obs[use]
        analyze(label,obs,{k:a[ix] for k,a in b.items()},y.loc[ix].reset_index(drop=True),z,keys,
                (t,{k:a[ix] for k,a in v.items()}),within=label=='within')


def peak_study():
    d,blocks,y,z,adj=elements()
    m=metadata()
    panel=table(TAB/'panel.parquet').set_index('id').loc[d.id]
    rows=panel.row.to_numpy()
    np.testing.assert_array_equal(rows,d.ref)
    assert d.panel.eq('element').all()
    mats={}
    for band,pre in [('full',''),('core','c'),('mid','m'),('outer','e')]:
        q=table(TAB/f'chromatin_{band}.parquet').set_index('row').loc[rows]
        a=chromatin(q,m)
        mats[pre+'O']=q
        for (k,day,j),v in a.items():
            if k in ['A','O','U']:
                blocks[pre+k,day,j]=v
    a=assay_atac(m,mats)
    target=y[[k for k in y if k.startswith(('T_','CAC_','CC_'))]]
    keys=['U','A','O']
    local=[s+k for s in 'cme' for k in ('A','O')]
    choices={'peak':keys,'plus_mid':keys+['mA','mO'],'plus_outer':keys+['eA','eO'],
             'local':keys+local,'local_only':['U']+local,
             'also_U':keys+local+['cU','mU','eU'],'separate':local+['cU','mU','eU']}
    for label,terms in choices.items():
        analyze(label,d,blocks,target,z,terms,a)
    for held in [1,2]:
        out=y[[f'batch{held}_{k}' for k in ['core','mid','outer','shape']]]
        other=adj[[k for k in adj if k[1]==str(3-held)]]
        for label in ('local','also_U','separate'):
            analyze(f'{label}_B{held}',d,blocks,out,z.join(other),choices[label],a)


def finish():
    f=pd.DataFrame(RECORDS)
    f.to_csv(TAB/'activity_bands.tsv.gz',sep='\t',index=False,na_rep='NA')
    pd.DataFrame(VAR,columns=['model','term','observed','repeat','within_date_noise','date_signal',
                             'additional']).to_csv(TAB/'activity_atac.tsv',sep='\t',index=False)
    pd.DataFrame(DIAG,columns=['model','method','key','min_eigen','component','without_key']
                ).to_csv(TAB/'activity_failure.tsv',sep='\t',index=False)
    pd.DataFrame(PATH).to_csv(TAB/'activity_path.tsv',sep='\t',index=False,na_rep='NA')
    manifest().to_csv(TAB/'activity_band_files.tsv',sep='\t',index=False)
    # The identical primary fits must reproduce before considering the alternatives.
    old=pd.read_csv(TAB/'activity_error.tsv.gz',sep='\t')
    ids=['model','method','target','term','omit']
    shared=f[f.model.isin(old.model)&f.method.eq('repeat')].set_index(ids)
    prev=old.set_index(ids).loc[shared.index]
    assert len(shared)>1000 and (prev.valid==shared.valid).all()
    np.testing.assert_allclose(shared.slope,prev.slope,equal_nan=True,atol=1.e-7)
    cols=['model','method','target','term']
    main=f[f.omit=='all'].set_index(cols).copy()
    rem=f[f.omit!='all'].groupby(cols)
    main['n_valid']=rem.valid.sum()
    for feat in ['slope','partial_r','std_effect']:
        sem=np.sqrt(18.)*rem[feat].std(ddof=0)
        sem[main.n_valid.ne(19)]=np.nan
        main[feat+'_lo']=main[feat]-2.100922*sem
        main[feat+'_hi']=main[feat]+2.100922*sem
    main.drop(columns='omit').reset_index().to_csv(TAB/'activity_bands_summary.tsv',sep='\t',index=False,na_rep='NA')
    x=main.reset_index()
    print('Agreement against primary',len(shared))
    print(x.query("term=='U' and target in ['T','CAC','f','T_core','T_mid','T_outer','T_shape']").pivot(
        index=['model','target'],columns='method',values='partial_r').round(3).to_string())
    print('Checks passed.')


if __name__=='__main__':
    region_study()
    peak_study()
    finish()
