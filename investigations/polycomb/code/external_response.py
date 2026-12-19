# investigations/polycomb/code/external_response.py
"""Do loci normally losing H3K27me3 or requiring Kdm6b show a familiar Bap1 response?"""
from genes_link import *
from gene_units import stat

def assign(x):
    external=pd.read_parquet(RET/'external_me3.parquet',use_threads=False)
    refs=external.set_index('landmark').reindex(x.landmark).reset_index(drop=True)
    assert x.chrom.equals(refs.chrom) and x.center.equals(refs.center)
    d=pd.concat([x,refs[[k for k in refs if k.startswith('P') or k in ('clean5','cleanF')]]],axis=1)
    for i,j in [('P7','P21'),('P12','P21'),('P7','P12')]:
        for name in ['IP','L','range','range_pair','IP_range','flank']:
            d[f'{j}m{i}_{name}']=d[j+'_'+name]-d[i+'_'+name]
    return d

def promoters(use):
    # For promoter tests mask the TSS window and obvious artifacts, and preserve one row per gene.
    x=read_panel('genes','tss',use)
    x=x[~x.ambiguous_symbol].reset_index(drop=True)
    g=assign(x)
    s=read(TAB/'ramesh_gene_map.tsv.gz')
    d=g.merge(s,on='name',how='left',validate='one_to_one')
    for lab,f in [('wb','adult_genes.tsv'),('young','p12_tads_genes.tsv'),('young_alt','p12_early_modality_genes.tsv')]:
        b=read(RDIR/f)
        b=b[~b.gene_symbol.duplicated(keep=False)].copy()
        b=b.rename(columns=dict(gene_symbol='name',baseMean=lab+'_mean',log2FoldChange=lab+'_d',padj=lab+'_q'))
        d=d.merge(b[['name',lab+'_mean',lab+'_d',lab+'_q']],how='left',on='name',validate='one_to_one')
    z=read(RDIR/'adult_genes.tsv').set_index('gene_symbol')
    z=z[~z.index.duplicated(keep=False)].reindex(d.name)
    d['RNA_ctrl']=np.log2(1+z[[k for k in z if k.startswith('ctrl')]].mean(axis=1).to_numpy())
    d['lnref']=np.log1p(d.nref)
    y=read(RDIR/'adult_te_age_sex_adjusted_genes.tsv')
    y=y[y.biotype.eq('protein_coding')&y.chrom.isin(AUTO)]
    y=y[~y.gene_id_unversioned.duplicated(keep=False)].set_index('gene_id_unversioned').reindex(d.ensembl)
    d['te_d']=y.log2FoldChange.to_numpy()
    return d

def ext_summary(d):
    out=[]
    base=(d.nref>=1)
    sets={'all':base,'active':base&d.epi_ac,'active_gain':base&d.epi_ac&d.ub_gain,'H3K27me3_up':base&d.me3_gain}
    for k in ['wt_me3','wt_direction','kdm_me3','kdm_rna','invitro_me3','zic_kdm_gain','zic_wt_loss']:
        for z in d[k].dropna().unique():
            sets[f'{k}_{z}']=d[k].eq(z)
            if k in ['wt_direction','kdm_me3']:
                sets[f'{k}_{z}_active']=d[k].eq(z)&d.epi_ac
                sets[f'{k}_{z}_active_gain']=d[k].eq(z)&d.epi_ac&d.ub_gain
    for group,mask in sets.items():
        a=d[mask]
        for marker in ['e_me3_c','e_me3_m','e_me3_d','me3_c','me3_m','me3_d','me3_ld','ac_c','ac_d','ub_c','ub_d',
                       'e_ub_d','e_ac_d','pc_d','k36me2_d','k36me3_d','atac_d','hmc_d','mc_d','sum_d',
                       'P7_range','P12_range','P21_range','P21mP7_range','P21mP12_range','P21mP7_L',
                       'me3_gain','me3_loss','ub_gain','young_d','young_alt_d','wb_d','te_d']:
            x=a[marker].dropna().astype(float)
            ms=x.mean() if len(x) else np.nan
            out.append(dict(group=group,marker=marker,n_total=len(a),n=len(x),positive=int((x>0).sum()),negative=int((x<0).sum()),
                     mean=ms,median=x.median() if len(x) else np.nan,p10=x.quantile(.1) if len(x) else np.nan,p90=x.quantile(.9) if len(x) else np.nan))
    return pd.DataFrame(out)

def kdm_matching(d):
    rows=[];stats=[]
    for label,high,low in [('WTloss',d.wt_direction.eq('Down'),d.wt_direction.isna()),
                    ('KDMloss',d.kdm_me3.eq('Up'),d.wt_direction.eq('Down')&d.kdm_me3.isna()),
                    ('ZIC',d.zic_wt_loss.eq('Up'),d.zic_wt_loss.eq('other'))]:
        use=d[high|low].copy()
        use['target']=high.reindex(use.index).astype(bool)
        use=use.reset_index(drop=True)
        for mode,cols in [('raw',[]),('external',['P7_range','P12_range','P21_range','lnref']),
                        ('adult',['P7_range','P12_range','P21_range','lnref','ub_c','ub_d','ac_c','ac_d','atac_c'])]:
            v=use.dropna(subset=cols)
            if len(v)<25 or v.target.sum()<10 or (~v.target).sum()<10:continue
            y=v.target.to_numpy()
            x=v[cols]
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter('error',PerfectSeparationWarning)
                    w,z,b=weigh(y,x)
            except (BalanceFailure,PerfectSeparationWarning) as exc:
                print('unsupported',label,mode,exc,flush=True)
                continue
            for k in ['me3_d','me3_c','e_me3_d','e_me3_c','ub_c','ub_d','ac_c','ac_d','k36me2_d','k36me3_d','atac_d',
                      'pc_d','wb_d','te_d','young_d','young_alt_d','P21mP7_range','P21mP12_range','P12_range','P21_range']:
                s=v[k].to_numpy()
                mask=np.isfinite(s)
                a=np.average(s[mask],weights=w[mask])
                c=np.average(s[mask],weights=z[mask])
                chrom,ix=np.unique(v.chrom,return_inverse=True)
                K=len(chrom)
                boot=np.random.default_rng(19735).multinomial(K,np.ones(K)/K,size=2000)
                vals=[]
                for h in [w,z]:
                    den=boot@np.bincount(ix[mask],weights=h[mask],minlength=K)
                    num=boot@np.bincount(ix[mask],weights=h[mask]*s[mask],minlength=K)
                    vals.append(np.divide(num,den,out=np.full_like(num,np.nan),where=den>0))
                lo,hi=np.nanquantile(vals[0]-vals[1],[.025,.975])
                rows.append(dict(test=label,mode=mode,marker=k,n_hi=int((y&mask).sum()),n_low=int((~y&mask).sum()),
                          eff_hi=1/(w@w),eff_low=1/(z@z),high=a,low=c,difference=a-c,chr_lower=lo,chr_upper=hi))
    return pd.DataFrame(rows)

def normal(d):
    out=[];bins=[]
    features=['P7_range','P12_range','P21_range','P21mP7_range','P21mP12_range','P12mP7_range','P21mP7_range_pair',
              'P21mP12_range_pair','P21mP7_L','P21mP12_L','P21mP7_IP_range','P21mP12_IP_range','P21mP7_flank',
              'e_me3_d','e_me3_c','k36me2_d','k36me3_d']
    for nm in features:
        f=d.dropna(subset=[nm])
        for target in ['me3_d','me3_m','me3_c','focal_d','ub_d','ac_d','k36me2_d','rna_cov_change']:
            if target==nm:continue
            z=stat(f[nm].to_numpy(),f[target].to_numpy(),f.chrom.to_numpy())
            out.append(dict(raw_feature=nm,target=target,**z))
        if f[nm].nunique()<10:continue
        select=pd.qcut(f[nm],4,labels=False,duplicates='raise')
        for group in range(4):
            a=f[select.eq(group)]
            bins.append(dict(feature=nm,group=group+1,n=len(a),mean=a[nm].mean(),median=a[nm].median(),effect=a.me3_d.mean(),
                             low_positive=int((a.me3_d>0).sum()),over1=int((a.me3_d>1).sum()),
                             under_minus1=int((a.me3_d< -1).sum()),positive_call=int(a.me3_gain.sum())))
    return pd.DataFrame(out),pd.DataFrame(bins)

def main(use):
    x=promoters(use)
    s=ext_summary(x);m=kdm_matching(x)
    write(s,TAB/f'published_summary_{use}.tsv')
    write(m,TAB/f'published_compare_{use}.tsv')
    pcols=['name','ensembl','chrom','center','wt_me3','wt_direction','kdm_me3','kdm_rna','invitro_me3','zic_kdm_gain','zic_wt_loss',
           'P7_range','P12_range','P21_range','P7_L','P12_L','P21_L','e_me3_d','me3_c','me3_d','me3_m','ac_c','ac_d','ub_d','ub_gain',
           'epi_ac','me3_gain','wb_d','young_d','young_alt_d','te_d','k36me2_d','k36me3_d']
    write(x[pcols],TAB/f'published_gene_{use}.tsv.gz',float_format='%.7g')
    sel=s[s.marker.isin(['P7_range','P12_range','P21_range','me3_d','e_me3_d','ub_d','ac_d','wb_d','young_d','me3_gain'])]
    print(sel.pivot(index=['group','n_total'],columns='marker',values='mean').round(3).to_string(),flush=True)
    print(m[m.marker.isin(['me3_d','e_me3_d','wb_d','te_d'])].pivot(index=['test','mode'],columns='marker',values='difference').round(3).to_string(),flush=True)
    d=assign(test_frame(use))
    r,b=normal(d)
    write(r,TAB/f'normal_H3K27me3_{use}.tsv')
    write(b,TAB/f'normal_H3K27me3_groups_{use}.tsv')
    write(d[['landmark','chrom','center','me3_d','focal_d','e_me3_d','k36me2_d','ac_d','ub_d']+[k for k in d if k.startswith(('P7','P12','P21'))]],
          TAB/f'normal_H3K27me3_sites_{use}.tsv.gz',float_format='%.7g')
    print(r[r.target.eq('me3_d')].round(3).to_string(index=False))
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('use',choices=['training','holdout','all'])
    main(ap.parse_args().use)
