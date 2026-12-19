# investigations/long_genes/components.py
"""Compare changes in intronic and splice-junction RNA on identical genes.

RNA and DNA are unpaired experiments. Chromosome omissions preserve
within-assay dependence among RNA measurements in the same animals.
"""
from introns import TAB,RNA,read,write,bam_list,pd,np,AUTO,hash_file
from pathlib import Path
from scipy.stats import rankdata,t as student
from itertools import product

SOURCES=['intron','junction','exon','salmon']
TARGETS=['share','total','ac','PC1','enh','gene']
BASIC=['log_length','density','log_bp','log_junctions','mean_intron','mean_junction','mean_exon','mean_salmon']
EXTERNAL=['normal_ex','P7_ex','P14_ex','adult_GC_defined_specificity','d4_signal','d8_signal','d14_signal']
EXTRA=['adult_ac_mean','adult_ub_mean','adult_PC1_mean','adult_enh_mean','adult_atac_mean']
SEED=532421


def get(name,rel=TAB,**kw):
    f=rel/name
    print('input',f,hash_file(f),flush=True)
    return read(f,**kw)


def prepare():
    s=bam_list()
    controls=s.iloc[:7]; mutants=s.iloc[7:]
    assert controls.condition.eq('ctrl').all() and mutants.condition.eq('mut').all()
    for k in ['age_days','sex','birth_date','collection_date']:
        np.testing.assert_array_equal(controls[k],mutants[k])
    for z in [controls,mutants]:
        np.testing.assert_array_equal(z.public_name.str[-1].astype(int),np.arange(1,8))
    names=s.public_name.tolist()
    size=get('adult_te_size_factors.tsv',RNA).set_index('sample').loc[names].size_factor.to_numpy()
    x=get('lab100_genes.tsv.gz')
    g=get('gradient_genes.tsv.gz')
    g=g[g.eligible&g.measured]
    assert len(g)==1508 and g.benchmark.sum()==1316
    x=x.set_index('gene_id',drop=False).loc[g.gene_id].reset_index(drop=True)
    assert x.main.all() and x.gid.is_unique and x.chrom.isin(AUTO).all()
    for k in ['gid','panel','chrom','start','end','strand']:
        np.testing.assert_array_equal(x[k],g[k])
    regions=get('intron_pairs_sense.tsv.gz')
    a=regions.groupby('gid')[names+['length']].sum().loc[x.gid]
    v=get('junction_counts.tsv.gz')
    b=v.loc[v.rule=='all'].set_index('gene_id').loc[x.gene_id]
    u=v.loc[v.rule=='universal'].set_index('gene_id').loc[x.gene_id]
    counts=names+['n_junctions']
    assert b.index.equals(u.index) and (b[counts]>=u[counts]).all().all() and (u[counts]>=0).all().all()
    e=get('adult_te_genes.tsv',RNA).set_index('gene_id').reindex(x.gene_id)
    p=get('salmon_adult_adjusted_normalized_counts.tsv',RNA).set_index('gene_id').loc[x.gene_id]
    plain=get('intron_pairs_no_clip_or_insertion.tsv.gz').groupby('gid')[names].sum().loc[x.gid]
    raw={'intron':a[names].to_numpy(),'junction':b[names].to_numpy(),'exon':e[['raw_'+k for k in names]].to_numpy(),
         'salmon':p[s.accession].to_numpy(),'universal':u[names].to_numpy(),'plain':plain.to_numpy()}
    assert np.array_equal(np.isnan(raw['exon']).all(axis=1),x.adult_TE_diff.isna())
    diff={};means={};matched={}
    for k,z in raw.items():
        if k=='salmon':normalized=z
        else:normalized=z/size
        score=np.log2(normalized+.5)
        if k in ['intron','plain']:
            # Reproduce the primary gradient pseudocount, added before depth scaling.
            score=np.log2((z+.5)/size)
        cmp=score[:,7:]-score[:,:7]
        diff[k]=cmp
        means['mean_'+k]=np.log2(normalized.mean(1)+.5)
        for i in range(7):matched[k+'_pair'+str(i+1)]=cmp[:,i]
        matched[k+'_mean_count']=z.mean(1)
        matched[k+'_change']=cmp.mean(1)
    for k,ref in [('intron',g.intronic_total),('exon',x.adult_TE_diff),('salmon',x.adult_exons_diff)]:
        np.testing.assert_allclose(diff[k].mean(1),ref,atol=1.e-7,equal_nan=True)
    dna=get('intervals.tsv.gz').set_index('gid').loc[x.gid]
    m=get('lab100_assays.tsv').set_index('k')
    cols=m.loc['adult_share','samples'].split(',')
    assert cols==['evoC-Bap1-'+tag+'-'+sex+batch for tag in ['ctrl','mut'] for sex in ['F','M'] for batch in ['','-B2']]
    mc,hmc=[dna[[a+'_'+k for a in cols]].to_numpy() for k in ['mc','hmc']]
    for k,v in [('share',100*hmc/(mc+hmc)),('total',100*(mc+hmc))]:
        z=v[:,4:]-v[:,:4]
        np.testing.assert_allclose(z.mean(1),x['adult_'+k+'_diff'],atol=1.e-6)
        for j in range(4):matched[k+'_pair'+str(j+1)]=z[:,j]
        diff[k]=z
    for k in TARGETS[2:]:
        v=x['adult_'+k+'_diff'].to_numpy()
        diff[k]=v[:,None]
    features=['gene_id','gid','name','chrom','start','end','panel','strand','length','artifact',
            'log_length','density','adult_RNA','adult_q','adult_mc_diff','adult_hmc_diff','adult_ub_diff',
            'adult_atac_diff',*['adult_'+t+'_diff' for t in TARGETS],*EXTERNAL,*EXTRA]
    d=x[features].copy()
    d['log_bp']=np.log2(a.length.to_numpy())
    d['log_junctions']=np.log2(b.n_junctions.to_numpy()+1)
    d=pd.concat([d,pd.DataFrame(means),pd.DataFrame(matched)],axis=1)
    assert d.columns.is_unique
    return d,raw,diff,size


def residual(x,base):
    # Covariates are fixed for the selected genes but regression coefficients
    # are re-estimated for each chromosome omission.
    if base.shape[1]==0:return x-x.mean(0)
    z=base-base.mean(0)
    z=z/z.std(0)
    y=x-x.mean(0)
    co,_,r,_=np.linalg.lstsq(z,y,rcond=1.e-9)
    assert r==z.shape[1]
    return y-z@co


def direct(v,z):
    x=v-v.mean(0)
    y=z-z.mean(0)
    return (x.T@y)/np.sqrt((x*x).sum(0)[:,None]*(y*y).sum(0))


def cross(u,v,same):
    # Mean off-diagonal covariance over disjoint matched pairs.
    mat=(u-u.mean(0)).T@(v-v.mean(0))/(len(u)-1)
    if same:
        n=mat.shape[0]
        assert mat.shape==(n,n)
        return (mat.sum()-mat.trace())/(n*(n-1))
    return mat.mean()


def reliability(a):
    y=a-a.mean(0)
    signal=cross(y,y,True)
    # Both terms use the same between-gene divisor (G − 1).
    ref=y.mean(1).var(ddof=1)-y.var(axis=1,ddof=1).sum()/((len(y)-1)*a.shape[1])
    np.testing.assert_allclose(signal,ref,atol=1.e-11)
    return signal,signal/y.mean(1).var(ddof=1)


def describe(data,base):
    arrays=list(data.values())
    x=np.concatenate(arrays,axis=1)
    off=np.cumsum([v.shape[1] for v in arrays])[:-1]
    names=list(data)
    d=dict(zip(names,np.split(residual(x,base),off,axis=1),strict=True))
    y=np.column_stack([d[k].mean(1) for k in SOURCES])
    t=np.column_stack([d[k].mean(1) for k in TARGETS])
    info={}
    for method,u,v in [('pearson',y,t),('rank',rankdata(y,axis=0),rankdata(t,axis=0))]:
        r=direct(u,v)
        for j,mark in enumerate(TARGETS):
            for i,k in enumerate(SOURCES):info[method,mark,k]=r[i,j]
            for i in range(1,4):info[method,mark,'intron_minus_'+SOURCES[i]]=r[0,j]-r[i,j]
    for i,k in enumerate(SOURCES):
        ref=[1,2,3] if i==0 else [0]
        a=residual(y[:,[i]],y[:,ref])
        b=residual(t,y[:,ref])
        r=direct(a,b)[0]
        for j,mark in enumerate(TARGETS):info['partial',mark,k]=r[j]
    for i,k in enumerate(SOURCES[:2]):
        a=residual(y[:,[i]],y[:,[1-i]])
        b=residual(t,y[:,[1-i]])
        for j,s in enumerate(direct(a,b)[0]):info['pair_partial',TARGETS[j],k]=s
    v={}
    for k in SOURCES+TARGETS[:2]:
        v[k],frac=reliability(d[k])
        info['between_pairs',k,'signal_variance']=v[k]
        info['between_pairs',k,'repeat_fraction']=frac
    for mark in TARGETS[:2]:
        for k in SOURCES:
            if min(v[mark],v[k])<=0:continue
            value=cross(d[k],d[mark],False)/np.sqrt(v[mark]*v[k])
            info['scaled_covariance',mark,k]=value
        for k in SOURCES[1:]:
            if min(v[mark],v[k],v['intron'])>0:
                info['scaled_covariance',mark,'intron_minus_'+k]=info['scaled_covariance',mark,'intron']-info['scaled_covariance',mark,k]
    return info


def jackknife(frame,values,metadata,covars):
    assert set(frame.chrom)==set(AUTO)
    design=frame[covars].to_numpy(float)
    results=[]
    for c in ['all',*AUTO]:
        ii=frame.chrom.ne(c).to_numpy()
        results.append(describe({k:d[ii] for k,d in values.items()},design[ii]))
    rows=[]
    for (method,outcome,measure),value in results[0].items():
        items=[z.get((method,outcome,measure),np.nan) for z in results[1:]]
        if any(pd.isna(items)):
            assert method=='scaled_covariance'
        half=student.ppf(.975,18)*np.std(items)*np.sqrt(18)
        rows.append(dict(**metadata,method=method,outcome=outcome,measure=measure,n=len(frame),
                         value=value,lo=value-half,hi=value+half,minimum=np.min(items),maximum=np.max(items)))
    return rows


def thinning(a,goal,rng):
    # A multivariate hypergeometric draw by sequentially sampling categories.
    # The population for a given gene is its vector of individual libraries.
    b=np.empty_like(a,dtype='i8')
    size=a.sum(axis=1)
    target=goal.copy()
    for i in range(a.shape[1]-1):
        b[:,i]=rng.hypergeometric(a[:,i],size-a[:,i],target)
        target=target-b[:,i]
        size=size-a[:,i]
    b[:,-1]=target
    np.testing.assert_array_equal(b.sum(1),goal)
    assert (b<=a).all() and (b>=0).all()
    return b


def controls(frame,arrays,raw,size,mask):
    # Paired omissions and all four pair assignments that preserve actual
    # collection, age, birth date and sex when two donors share their stratum.
    z={k:v[mask] for k,v in arrays.items()}
    report=[]
    for nm,pattern in [('base',np.arange(7)),('swap_23',[0,2,1,3,4,5,6]),
                       ('swap_67',[0,1,2,3,4,6,5]),('swap_both',[0,2,1,3,4,6,5])]:
        current={k:v.copy() for k,v in z.items()}
        for k in SOURCES:
            c=raw[k][mask]
            u=np.log2(c+.5) if k=='salmon' else (np.log2((c+.5)/size) if k=='intron' else np.log2(c/size+.5))
            current[k]=u[:,7:][:,pattern]-u[:,:7]
            np.testing.assert_allclose(z[k].mean(1),current[k].mean(1),atol=1.e-12)
        for skip in ['none',*SOURCES[:1],'share']:
            for i in range(1 if skip=='none' else current[skip].shape[1]):
                d={k:(np.delete(v,i,axis=1) if (skip=='intron' and k in SOURCES) or
                       (skip=='share' and k in TARGETS[:2]) else v) for k,v in current.items()}
                if skip!='none' and nm!='base':continue
                info=describe(d,np.empty((mask.sum(),0)))
                for (kind,measure,key),result in info.items():
                    if measure=='share' and kind in ['rank','pearson','scaled_covariance','pair_partial']:
                        report.append(dict(pairing=nm,removed=skip,unit=i+1 if skip!='none' else 0,
                                     kind=kind,measure=key,value=result))
    write(pd.DataFrame(report),TAB/'component_omissions.tsv')
    rng=np.random.default_rng(SEED)
    a,b=[raw[k][mask].astype('i8') for k in ['intron','junction']]
    total=np.minimum(a.sum(1),b.sum(1))
    z=z['share'].mean(1)[:,None]
    records=[]
    for i in range(100):
        p,q=[thinning(v,total,rng) for v in [a,b]]
        y=np.column_stack([(np.log2(t[:,7:]+.5)-np.log2(t[:,:7]+.5)).mean(1) for t in [p,q]])
        # A uniform offset from library scaling cancels from each correlation.
        for label,f in [('rank',lambda v:rankdata(v,axis=0)),('pearson',lambda v:v)]:
            r=direct(f(y),f(z))[:,0]
            records.append(dict(draw=i,kind=label,intron=r[0],junction=r[1],gap=r[0]-r[1]))
    print('equal depth',pd.DataFrame(records).groupby('kind').gap.agg(['min','median','max']),flush=True)
    print('intron deeper',np.sum(a.sum(1)>b.sum(1)),len(total),flush=True)
    write(pd.DataFrame(records),TAB/'component_thinning.tsv')


def frequency(frame,chosen):
    summary=[]
    for name,mask in [('all',frame.panel.notna()),('common',chosen)]:
        for typ,z in frame[mask].groupby('panel'):
            if len(z)==0:continue
            tests={'intron_down':z.intron_change<0,'exon_down':z.salmon_change<0,
                'splice_down':z.junction_change<0,'share_down':z.adult_share_diff<0,
                'H_down':z.adult_hmc_diff<0,'M_up':z.adult_mc_diff>0,'Ac_down':z.adult_ac_diff<0,
                'enh_down':z.adult_enh_diff<0,'gene_down':z.adult_gene_diff<0}
            for k in ['splice_down','H_down','M_up','Ac_down','enh_down','gene_down']:
                # Store all marginal counts and progressively stricter intersections.
                sel=list(tests)[:list(tests).index(k)+1]
                p=np.logical_and.reduce([tests[u].to_numpy() for u in sel])
                summary.append(dict(sample=name,panel=typ,n=len(z),through=k,n_joint=p.sum()))
            summary.append(dict(sample=name,panel=typ,n=len(z),through='individual',n_joint=np.nan,
                   **{k:int(v.sum()) for k,v in tests.items()}))
    write(pd.DataFrame(summary),TAB/'component_calls.tsv')


def run():
    frame,raw,array,size=prepare()
    results=[];inclusion=[]
    for variant,threshold in [('main',10),('main',25),('main',50),('universal',10),('plain',10),('no_mask',10)]:
        sels={'intron':'plain' if variant=='plain' else 'intron',
              'junction':'universal' if variant=='universal' else 'junction'}
        valid=np.logical_and.reduce([raw[sels.get(k,k)].mean(1)>=threshold for k in SOURCES])
        if variant=='no_mask':valid&=~frame.artifact.to_numpy()
        eligible=valid&frame.panel.eq('other').to_numpy()
        print('counts',variant,threshold,valid.sum(),eligible.sum(),flush=True)
        if variant=='main' and threshold==10:
            frame['measured_all']=valid
            frequency(frame,valid)
            controls(frame,array,raw,size,eligible)
        for model,features in [('none',[]),('abundance',BASIC),('normal',BASIC+EXTERNAL),('average_state',BASIC+EXTERNAL+EXTRA)]:
            mask=eligible&np.isfinite(frame[features].to_numpy(float)).all(1)
            meta=dict(specification=variant,read_cut=threshold,control=model)
            inclusion.append(dict(**meta,genes=len(frame),threshold=valid.sum(),outside=eligible.sum(),n=mask.sum()))
            values={k:array[sels.get(k,k)][mask] for k in SOURCES+TARGETS}
            results.extend(jackknife(frame[mask],values,meta,features))
    write(frame,TAB/'component_genes.tsv.gz',float_format='%.12g')
    write(pd.DataFrame(inclusion),TAB/'component_support.tsv')
    y=pd.DataFrame(results)
    write(y,TAB/'component_effects.tsv.gz',float_format='%.10g')
    print(y.query("outcome=='share' and method in ['rank','scaled_covariance','pair_partial'] and control=='none'").pivot(
          index=['specification','read_cut','n','method'],columns='measure',values='value').round(3).to_string())
    print(y.query("outcome=='share' and specification=='main' and read_cut==10 and method in ['pearson','rank','scaled_covariance','pair_partial']").pivot(
          index=['control','n','method'],columns='measure',values='value').round(3).to_string())


if __name__=='__main__':run()
