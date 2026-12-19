# reviews/histone_overlap/versions.py
"""Record older plot candidates and distinguish conditional overlap from normalized z-score."""
from fixed import *
from datetime import datetime,timezone

def inspect(out):
    print(sys.version,pd.__version__)
    out.mkdir(exist_ok=False)
    cases=[('March','260304_randomizeregions'),('June','260623_K27ac_me3_K119ub_K4me3_ATAC'),
           ('September_A','260924_Milo_H2AK119ub_crosswise'),('September_B','260928_Milo_H2AK119ub_crosswise')]
    allrows=[]
    for alias,name in cases:
        run=RUN/name
        m=only(run,'*_multi.csv')
        d=pd.read_csv(source(m))
        print(alias,m.name,d.shape)
        for feat in [s.split('.')[0] for s in d.columns if s.endswith('.order.id')]:
            x=d.loc[:,d.columns.str.startswith(feat+'.')].rename(columns=lambda c:c.split('.')[-1])
            for r in x.itertuples():
                allrows.append(dict(archive=alias,source=feat,target=r.name,n_query=r.n_regionA,n_target=r.n_regionB,
                                    overlaps=r.n_overlaps,mean=r.mean_perm_test,standardized=r.z_score,
                                    normalized=r.norm_zscore))
        pdf=source(only(run,'*_associations.pdf'))
        stem={'March':'genome_candidates','June':'resampled_candidates','September_A':'age_resampled','September_B':'age_masked'}
        shutil.copyfile(pdf,out/(stem[alias]+'.pdf'))
        if alias=='March':
            source(run/'assoc_analysis_randomizeregions.qmd')
            source(run/'epi_randomizeregions_results.RData')
            plot=source(run/'corrplot/fullpeak/fullpeak_log2OE.png')
            shutil.copyfile(plot,out/'fullpeak_OE.png')
        else:source(only(run,'*_permtest.rds'))
    v=pd.DataFrame(allrows)
    v.to_csv(out/'older.tsv',sep='\t',index=False)
    # Confirm which September labels and pair counts can be recovered from the surviving BEDs.
    beds={p.stem:clean(intervals(p)) for p in sorted((OVER/'ub_histone_peaks').glob('*.bed'))}
    for n,a in beds.items():
        print(n,'regions',len(a),'widths',np.unique(a.end-a.start)[:8])
    for r in v[v.archive.str.startswith('September')].itertuples():
        a,b=beds[r.source],beds[r.target]
        assert len(a)==r.n_query and len(b)==r.n_target and counts(a,b).sum()==r.overlaps
    print('Both earlier association tables match all 36 direct pair counts in surviving BEDs')
    march={}
    for name in queries['adult']:
        t=input_table(name)
        for label,w in [('up','up'),('dn','down')]:
            x=t[t.label.eq(label)].copy()
            march[rename.get(name,name)+'_fullpeak_'+w]=x
    # Full autosomal ATAC rows, and histone peaks with assigned summit information, match this workbook version.
    chosen={k:(x if k.startswith('ATAC') else x[x.Summit_Chr.notna()]) for k,x in march.items()}
    compare=[]
    for r in v[v.archive.eq('March')].itertuples():
        if r.source in march and r.target in march:
            a,b=march[r.source],march[r.target]
            assert len(chosen[r.source])==r.n_query and len(chosen[r.target])==r.n_target
            pairs=counts(chosen[r.source],chosen[r.target]).sum()
            assert pairs==r.overlaps
            compare.append(dict(recovered_pairs=pairs,query=r.source,target=r.target,archived_n=r.n_query,all_rows=len(a),
                                with_summit=a.Summit_Chr.notna().sum(),archived_pairs=r.overlaps,
                                all_pairs=counts(a,b).sum(),with_summit_pairs=counts(a[a.Summit_Chr.notna()],b[b.Summit_Chr.notna()]).sum()))
    z=pd.DataFrame(compare)
    print(z.groupby('query')[['archived_n','all_rows','with_summit']].first().to_string())
    print('March matches without summit criterion',sum(z.all_pairs.eq(z.archived_pairs)),'of',len(z),'with summit',sum(z.with_summit_pairs.eq(z.archived_pairs)))
    z.to_csv(out/'genome_counts.tsv',sep='\t',index=False)
    manifest(out/'inputs.tsv')
    print('PASS')
if __name__=='__main__':inspect(Path(sys.argv[1]))
