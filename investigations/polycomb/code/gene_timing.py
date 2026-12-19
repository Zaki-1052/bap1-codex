# investigations/polycomb/code/gene_timing.py
"""Test H3K36me2-conditioned changes in gene-level nuclear RNA across stages."""
from age_scores import *
from side_evidence import chromosome_draws
from laas_windows import trap_scores
from age_interaction import ordered_tracks,estimate as age_estimate
from regions import center_window
from scipy.stats import t

RGENE=R/'investigations/rna/tables'
ARN=['early_genotype','adult_genotype','genotype_age_interaction']
NAM=['P7_Math1','P7_Neurod1','P21_Neurod1']

def support(d,g,key):
    loc=center_window(d,4001)
    i,j=find_overlaps(loc,g).T
    n=np.bincount(i,minlength=len(d))
    a,b=loc.start.to_numpy()[i],loc.end.to_numpy()[i]
    full=(a>=g.start.to_numpy()[j])&(b<=g.end.to_numpy()[j])&(n[i]==1)
    ids=np.full(len(d),-1,dtype='i8')
    ids[i[full]]=j[full]
    print('sites inside one coding gene in',key,full.sum(),flush=True)
    return ids

def assign_genes():
    d=test_frame('all')
    g=read(OUT/'genes.tsv.gz')
    assert g.ensembl.is_unique
    prev=read(RGENE/'gencode_vM10_genes_bed_coordinates.tsv')
    q=prev[prev.biotype.eq('protein_coding')&prev.chrom.isin(AUTO)].reset_index(drop=True)
    k=support(d,g,'vM25');h=support(d,q,'vM10')
    use=(k>=0)&(h>=0)
    newer=g.iloc[k[use]].reset_index(drop=True)
    older=q.iloc[h[use]].reset_index(drop=True)
    v=d[use].reset_index(drop=True)
    same=newer.ensembl.eq(older.gene_id_unversioned)&newer.strand.eq(older.strand)
    same &= ~older.gene_id_unversioned.isin(q.loc[q.gene_id_unversioned.duplicated(False),'gene_id_unversioned'])
    print('same IDs and strand',same.sum(),'of',len(v))
    for col in ('ensembl','name','strand'):v[col]=newer[col]
    v['length']=newer.end-newer.start
    v['lnbp']=np.log(v.length)
    v['pos']=(v.center-newer.tss).abs()/v.length
    v['id10']=older.gene_id
    v['id25']=newer.gene_id
    z=v[same].sort_values(['ac_c','center'],ascending=[False,True]).drop_duplicates('ensembl').reset_index(drop=True)
    assert z.id10.is_unique and z.ensembl.is_unique
    print('one high-acetylation site per gene',len(z),flush=True)
    meta=read(RGENE/'public_rnaseq_biology.tsv')
    counts=read(RGENE/'salmon_joint_unadjusted_normalized_counts.tsv').set_index('gene_id')
    assert meta.accession.is_unique and len(meta)==24 and set(counts.columns)==set(meta.accession)
    x=counts.reindex(z.id10)
    for label in ARN:
        y=read(RGENE/f'salmon_joint_adjusted_{label}.tsv')
        b=y.set_index('gene_id',verify_integrity=True).loc[z.id10].reset_index()
        assert b.gene_id_unversioned.equals(z.ensembl)
        z['log2_'+label]=b.log2FoldChange
        z['padj_'+label]=b.padj
        z['se_'+label]=b.lfcSE
        if label=='early_genotype':
            z['baseMean']=b.baseMean
            z['model']=b.in_model
        else:
            np.testing.assert_allclose(z.baseMean,b.baseMean,atol=1e-6,equal_nan=True)
            assert z.model.equals(b.in_model)
    use=z.model & z[['log2_'+k for k in ARN]].notna().all(axis=1)
    print('modeled at both ages',use.sum(),flush=True)
    v=z[use].reset_index(drop=True)
    np.testing.assert_allclose(v.log2_adult_genotype-v.log2_early_genotype,v.log2_genotype_age_interaction,atol=1e-6)
    external=trap_scores()[NAM]
    w=v.join(np.log2(1+external),on='ensembl',validate='1:1')
    raw=counts.loc[w.id10,meta.accession].to_numpy(float)
    assert np.isfinite(raw).all() and raw.min()>=0
    return w,raw,meta

def designs(meta):
    assert set(meta.stage)=={'p12','adult'} and set(meta.condition)=={'ctrl','mut'}
    geno=meta.condition.eq('mut').astype(float).to_numpy()
    stage=meta.stage.eq('adult').astype(float).to_numpy()
    grouping=meta[['age_days','sex','birth_date','collection_date']].astype(str).agg('-'.join,axis=1)
    strata=pd.get_dummies(grouping,dtype=float).to_numpy()
    x=np.column_stack([strata,geno,stage*geno])
    assert np.linalg.matrix_rank(x)==x.shape[1]
    return x

def linear(y,meta):
    z=designs(meta)
    beta=np.linalg.lstsq(z,y,rcond=None)[0]
    res=y-z@beta
    df=len(y)-len(beta)
    var=np.linalg.inv(z.T@z)*(res@res)/df
    results=[]
    for name,a,b in [('P11_P12',1,0),('adult',1,1),('adult_minus_early',0,1)]:
        j=np.r_[np.zeros(len(beta)-2),a,b]
        estimate=j@beta
        h=t.ppf(.975,df)*np.sqrt(j@var@j)
        # Check the direct coefficient with the fitted model for both genotype indicator columns.
        results.append(dict(age=name,estimate=estimate,low=estimate-h,high=estimate+h,df=df))
    np.testing.assert_allclose(results[1]['estimate']-results[0]['estimate'],results[-1]['estimate'])
    return results

def assign_weights(x,mode,extra=()):
    source=assay_panels(x)
    a,b=source['k36me2'],source['k36me3']
    fitted=[];rows=[];rejected=[]
    for j,(u,k,v) in enumerate(pairs('balanced')):
        chosen=(a[:,1,u]-a[:,0,u]).mean(axis=1)
        cut=np.quantile(chosen,[.25,.75]);above=(chosen>=cut[1]);use=above|(chosen<=cut[0])
        d=x[use].copy()
        d['k36_baseline']=a[use,0][:,k].mean(axis=1)
        d['tri_baseline']=b[use,0][:,k].mean(axis=1)
        cov=design_for(d,'base')
        for name in ['lnbp','pos']:
            cov[name]=d[name];cov[name+'_sq']=d[name]**2
        if mode=='normal':
            for name in NAM:cov[name]=d[name]
        for name in extra:cov[name]=d[name]
        target=above[use]
        try:
            with warnings.catch_warnings():
                warnings.simplefilter('error',PerfectSeparationWarning)
                hi,lo,bal=weigh(target,cov)
        except (PerfectSeparationWarning,BalanceFailure) as e:
            rejected.append(dict(contrast=mode,split=j,reason=str(e)))
            continue
        w=np.zeros((len(x),2))
        w[use]=np.column_stack([hi,lo])
        contrast=w[:,0]-w[:,1]
        fitted.append(w)
        rows.append(dict(contrast=mode,split=j,n=len(x),upper=target.sum(),lower=(~target).sum(),
            ess_high=1/(hi@hi),ess_low=1/(lo@lo),max_smd=bal.weighted_smd.abs().max(),selected=contrast@chosen,
            held=contrast@((a[:,1,v]-a[:,0,v]).mean(axis=1)),age_RNA=contrast@x.log2_genotype_age_interaction,
            adult_RNA=contrast@x.log2_adult_genotype,early_RNA=contrast@x.log2_early_genotype))
    if not fitted:raise ValueError('No overlap with specified covariates')
    return np.mean(fitted,axis=0),rows,rejected

def estimates(x,w,raw,meta,mode):
    rows=[];readouts=[];lib=[]
    a,b=w.T
    np.testing.assert_allclose(w.sum(axis=0),np.ones(2))
    genome=chromosome_draws(x.chrom)
    for label in ['log2_'+k for k in ARN]+['lnbp','pos','e_me3_d','me3_d','ub_d','ac_d','k36me2_d','rna_cov_change',*NAM]:
        values=x[label].to_numpy()
        valid=np.isfinite(values)
        wa=a*valid;wb=b*valid
        wa/=wa.sum();wb/=wb.sum()
        v=np.where(valid,values,0)
        sums=genome(np.column_stack([wa*v,wb*v,wa,wb]))
        boot=sums[:,0]/sums[:,2]-sums[:,1]/sums[:,3]
        ci=np.quantile(boot,[.025,.975])
        rows.append(dict(contrast=mode,measure=label,n=len(x),eligible=valid.sum(),upper=wa@v,lower=wb@v,
                    estimate=(wa-wb)@v,chr_low=ci[0],chr_high=ci[1],n_positive=(values>0).sum(),
                    n_negative=(values<0).sum(),n_unknown=(~valid).sum()))
    for pc in [1,10]:
        z=np.log2(raw+pc)
        q=(a-b)@z
        readouts.extend([{**r,'contrast':mode,'measure':f'log_counts_plus_{pc}'} for r in linear(q,meta)])
        for j,t0 in enumerate(meta.itertuples()):
            lib.append(dict(contrast=mode,measure=f'log_counts_plus_{pc}',sample=t0.accession,
                  stage=t0.stage,condition=t0.condition,upper=a@z[:,j],lower=b@z[:,j],difference=q[j]))
    q=[]
    for age in ['P12','adult']:
        names=ordered_tracks(age)
        p=fetch('ub','local',columns=['row',*names]).set_index('row').loc[x.row]
        r=p[names].to_numpy(float)
        q.append(np.log2((a@r)/(b@r)))
    effect=age_estimate(q)
    return rows,readouts,lib,dict(contrast=mode,**effect)

def run():
    d,counts,meta=assign_genes()
    results=[];rna=[];samples=[];hist=[];trace=[];splits=[];failed=[]
    eligible=d.baseMean.ge(100)
    tests={'expressed':eligible,'all':np.ones(len(d),bool),'normal':eligible&d[NAM].notna().all(axis=1)}
    for label,keep in tests.items():
        x=d[keep].reset_index(drop=True)
        print('assigning',label,len(x),'genes',flush=True)
        weights,summary,errs=assign_weights(x,label)
        splits.extend(summary);failed.extend(errs)
        ans,score,obs,m=estimates(x,weights,counts[keep],meta,label)
        results.extend(ans);rna.extend(score);samples.extend(obs);hist.append(m)
        trace.append(pd.DataFrame(dict(contrast=label,landmark=x.landmark,id10=x.id10,id25=x.id25,
                           w_high=weights[:,0],w_low=weights[:,1])))
    cols=['landmark','chrom','center','ensembl','id10','id25','name','strand','length','pos','model','baseMean','me3_d','k36me2_d',
          'e_me3_d','ub_d','ac_d',*NAM]+[k+'_'+label for k in ['log2','padj','se'] for label in ARN]
    write(d[cols],TAB/'timing_genes.tsv.gz')
    write(pd.concat(trace,ignore_index=True),TAB/'timing_gene_weights.tsv.gz')
    write(pd.DataFrame(splits),TAB/'timing_gene_splits.tsv')
    write(pd.DataFrame(failed,columns=['contrast','split','reason']),TAB/'timing_gene_failures.tsv')
    for records,key in [(results,'effects'),(rna,'rna_models'),(samples,'rna_samples'),(hist,'histone')]:
        x=pd.DataFrame(records)
        write(x,TAB/f'timing_gene_{key}.tsv')
        if key=='rna_samples':continue
        if key=='effects':x=x[x.measure.str.startswith('log2')]
        print(x.round(3).to_string(index=False),flush=True)
if __name__=='__main__':run()
