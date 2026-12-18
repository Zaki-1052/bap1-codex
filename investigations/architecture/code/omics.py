# investigations/architecture/code/omics.py
"""DNA modification, histones and RNA on the same external genomic grid."""
from maturation import *
import pyarrow as pa
pa.set_cpu_count(1)
pa.set_io_thread_count(1)

def summaries(d):
    u=pd.read_parquet(WORK/'retained/contacts/multi25.parquet',use_threads=False)
    u=u.loc[u.clean].copy()
    u['idx']=centered(u,u.start)
    u=u[u.idx.isin(d.index)].copy()
    chrom=pd.read_csv(RESEARCH/'manifests/chromatin_tracks.tsv',sep='\t')
    chrom=chrom[(chrom.role=='primary')&chrom.mark.isin(['ac','ub','me3','atac','k36me2','k36me3','ring'])]
    chrom=chrom[['track','stage','mark','condition','batch','replicate']].copy()
    evo=pd.read_csv(RESEARCH/'manifests/evoc_samples.tsv',sep='\t')
    evo=evo[['sample_id','stage','condition','batch','sex']].copy()
    evo['condition']=evo.condition.map({'control':'ctrl','mutant':'mut'})
    assert evo.condition.notna().all()
    check=u.groupby('idx').size().loc[d.index].to_numpy()
    assert (check==d.n25.to_numpy()).all()
    # Histone and accessibility are relative within-library tracks.
    v=u.groupby('idx')[chrom.track.to_list()].mean().loc[d.index]
    assert v.min().min()>0
    value=np.log2(v)
    meta=[chrom.assign(unit='log2 signal')]
    # Read original autosomal CG matrices independently. Use only sites
    # in the union of the selected clean 25 kb intervals for each Mb.
    vals=pd.DataFrame(index=d.index,columns=[s+'_'+k for s in evo.sample_id for k in ['mc','hmc']],dtype=float)
    nsites=pd.Series(0,index=d.index,dtype=int)
    checks=[]
    sub=['mc','hmc','total','fraction']
    for c in AUTOS:
        du=u[u.chrom==c]
        with np.load(WORK/'retained/cg'/f'{c}.npz') as h:
            pos=h['pos']; r=h['rates']
            assert np.array_equal(h['sample_id'],evo.sample_id)
        ok=(r>=0).all(axis=(1,2))&np.isin(pos//25000,du.start.to_numpy()//25000)
        keep=(pos[ok]+500000)//SIZE
        rate=r[ok].reshape(-1,32)
        for k,n in zip(*np.unique(keep,return_counts=True)):
            loc=IX[c,k*SIZE]
            nsites.loc[loc]=n
            vals.loc[loc]=rate[keep==k].mean(axis=0)/10
        n=du.groupby('idx').ncg.sum()
        assert np.array_equal(n,nsites.loc[n.index])
        calc=(du[vals.columns].mul(du.ncg,axis=0).groupby(du.idx).sum().div(n,axis=0)*100)
        err=(calc-vals.loc[n.index]).abs().max().max()
        assert err<1e-4
        checks.append([c,len(n),n.sum(),err])
        print(c,n.sum(),err)
    assert np.array_equal(vals.notna().all(axis=1),nsites>0)
    assert np.array_equal(vals.isna().all(axis=1),nsites.eq(0))
    print("no common dyads:",d.loc[nsites==0,["chrom","center"]])
    write(pd.DataFrame(checks,columns=['chrom','bins','sites','max_abs_error_pp']),'dyad_checks.tsv')
    write(nsites.rename('n_common').reset_index(),'site_counts.tsv')
    for s in evo.sample_id:
        vals[s+'_total']=vals[s+'_mc']+vals[s+'_hmc']
        vals[s+'_fraction']=100*vals[s+'_hmc']/vals[s+'_total']
    for mark in sub:
        meta.append(evo.assign(track=evo.sample_id+'_'+mark,mark=mark,unit='percent'))
    # Sum adult RNA counts on exactly the tested clean sub-bins. Also keep
    # a geometric mean of per-sub-bin abundances and avoid a zero log.
    rna=pd.read_csv(CR/'rna_bin_counts.tsv.gz',sep='\t')
    info=pd.read_csv(CR/'rna_bin_libraries.tsv',sep='\t')
    assert info['sample'].to_list()==[f'RNAseqLate{g}{i}' for g in ('Ctrl','Mut') for i in range(1,8)]
    assert np.array_equal(rna[info['sample']].sum().to_numpy(),info.assigned_in_analysis.to_numpy()) or (rna[info['sample']].sum().to_numpy()>=info.assigned_in_analysis.to_numpy()).all()
    rc=u[['chrom','start','end','idx']].merge(rna,on=['chrom','start','end'],validate='1:1')
    assert len(rc)==len(u)
    scale=info.effective.to_numpy()/1.e6
    cpm=rc[info['sample']]/scale
    bulk=[]
    for mark,out in [('RNA_sum',np.log2(cpm.groupby(rc.idx).sum()+.1)),('RNA_sub',np.log2(cpm+.1).groupby(rc.idx).mean())]:
        ids=info['sample']+'_'+mark
        bulk.append(out.set_axis(ids,axis=1).loc[d.index])
        meta.append(info.assign(track=ids,condition=np.repeat(['ctrl','mut'],7),mark=mark,unit='log2 CPM + 0.1'))
    # For the joint RNA measure, use workbook common coding genes. Exclude
    # low abundance by pooled mean across both genotypes within each age.
    ra=RESEARCH/'investigations/rna/tables'
    g=pd.read_csv(RESEARCH/'results/core/genes.tsv.gz',sep='\t')
    g=g[g.clean&~g.ambiguous_symbol&(g.gene_type=='protein_coding')&g.chrom.isin(AUTOS)].copy()
    assert g.name.is_unique
    g['idx']=centered(g,g.tss)
    counts=pd.concat([pd.read_csv(ra/(name+'_inferred_integer_counts.tsv'),sep='\t',index_col='gene_symbol').add_prefix(prefix)
                     for name,prefix in [('p12_tads',''),('adult','adult_')]],axis=1,join='inner')
    g=g[g.name.isin(counts.index)&g.idx.isin(d.index)].set_index('name')
    sf=pd.read_csv(ra/'p12_tads_recovered_joint_library_factors.tsv',sep='\t')
    assert counts.columns.to_list()==sf['sample'].to_list()
    normalized=counts.loc[g.index]/sf.normalized_size_factor.to_numpy()
    ok=(normalized.iloc[:,:10].mean(axis=1)>=50)&(normalized.iloc[:,10:].mean(axis=1)>=50)
    x=np.log2(normalized+1)
    original=pd.read_csv(CR/'switch_RNA_sample_log2.tsv',sep='\t',index_col='gene')
    common=original.dropna().index.intersection(x.index)
    assert len(common)>50
    err=(original.loc[common]-x.loc[common]).abs().max().max()
    assert err<1e-6
    print('RNA',len(common),err,'tested',ok.sum())
    gene=x[ok].groupby(g.idx[ok]).mean()
    sf.stage=sf.stage.replace({'early':'P12'})
    meta.append(sf.assign(track=sf['sample'],mark='RNA_gene',unit='log2 normalized + 1'))
    write(pd.concat([g[['chrom','tss','idx']],ok.rename('abundant'),x],axis=1).reset_index(),'genes.tsv.gz')
    value=pd.concat([value,vals,*bulk,gene],axis=1)
    md=pd.concat(meta,ignore_index=True)
    assert md.track.is_unique and set(md.track)==set(value.columns)
    write(md,'omics_tracks.tsv')
    write(value.loc[d.index].reset_index(),'omics_values.tsv.gz')
def omics(d):
    meta=read('omics_tracks.tsv')
    values=read('omics_values.tsv.gz').set_index('idx').loc[d.index]
    return {mark:{(a,b):values[g.track].to_numpy() for (a,b),g in group.groupby(['stage','condition'])} for mark,group in meta.groupby('mark')}
def by_group(group):
    return [group[s,c] for s in ('P12','adult') if (s,'ctrl') in group for c in ('ctrl','mut')]
def run():
    d,b=load()
    a=axes(d)
    allgroups=omics(d)
    Z=covariates(d)
    rows=[]
    samples=[]
    for mark,g in allgroups.items():
        groups=by_group(g)
        y=np.column_stack(groups)
        n=[v.shape[1] for v in groups]
        ok=np.isfinite(y).all(axis=1)
        y=y[ok]
        print(mark,n,ok.sum())
        for axis in ['mature','neonatal','early','late','aged','h_age','same_day','stage','life']:
            x=z(a.loc[ok,axis].to_numpy())
            for cov in (['none','base','comp'] if axis=='mature' else ['none']):
                ctrl=Z[cov][ok] if cov!='none' else None
                xr=residual(x,ctrl)
                yr=residual(y,ctrl)
                proj=slope(xr,yr)
                sets=np.split(proj,np.cumsum(n)[:-1])
                mn=np.column_stack([m.mean(axis=1) for m in np.split(yr,np.cumsum(n)[:-1],axis=1)])
                contrast=CON if len(n)==4 else {'adult':np.array([-1,1])}
                ch=chromstats(d.chrom[ok].to_numpy(),xr,mn@np.stack(list(contrast.values())).T)
                for i,(c,v) in enumerate(contrast.items()):
                    row=welch(sets,v)
                    delta=mn@v
                    row.update(ch.iloc[i].to_dict())
                    row.update(mark=mark,axis=axis,cov=cov,contrast=c,bins=len(x),rho=rho(xr,delta),r=np.mean(z(xr)*z(delta)))
                    rows.append(row)
                if axis=='mature':
                    for col,(grp,gs) in enumerate(zip(groups,sets)):
                        for j,val in enumerate(gs):
                            k=col if len(n)==4 else col+2
                            samples.append([mark,cov,k,j,val])
    out=pd.DataFrame(rows)
    write(out,'omics_effects.tsv')
    write(pd.DataFrame(samples,columns=['mark','cov','group','within_group','estimate']),'omics_projections.tsv')
    print(out.query("axis=='mature' & contrast=='adult'")[['mark','cov','estimate','lo','hi','r','chr_lo','chr_hi']].round(4).to_string(index=False))
def examples():
    d,b=load()
    g=read('genes.tsv.gz')
    gene_list=['Gabra6','Pmepa1','Bend7','Ntn1','Pkdcc','Clip4','Svil','Adgrl2','Pced1b']
    v=pd.read_csv(CR/'switch_atlas.tsv',sep='\t')
    a=axes(d)
    q=d[['chrom','center','start','end','n25','n100','raw_B0','raw_B14','raw_B21','raw_B56','raw_old']].join(a[['mature','h_age','aged']])
    for k in ('pc','transAB','raw_color'):
        for e,val in effects(b[k]).items():q[k+'_'+e]=val
    sub=g.loc[g.name.isin(gene_list),['idx','name','tss','abundant']].copy()
    sub=sub.join(q,on='idx')
    sub=sub.merge(v[['name','P13_change','adult_change','did','adult','control_age']],on='name',how='left',validate='1:1')
    print('examples missing from filtered data',set(gene_list)-set(sub.name))
    write(sub,'examples.tsv')
if __name__=='__main__':
    for k in sys.argv[1:]:
        if k=='summaries':summaries(load()[0])
        elif k=='run':run()
        elif k=='examples':examples()
        else:raise ValueError(k)
