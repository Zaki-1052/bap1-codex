# investigations/polycomb/code/events.py
"""Ascertain how often the joint score identifies an actual acquired H3K27me3 peak."""
from joint import *
from itertools import product

def compare(d,up,event,endpoint,population,b=10000):
    case=np.asarray(up,dtype=bool)
    response=np.asarray(event,dtype=bool)
    if len(case)<10 or not case.any() or case.all():raise ValueError((population,len(case),case.sum()))
    obs=np.column_stack((case&response,case,~case&response,~case)).astype(int)
    a,c,h,k=obs.sum(axis=0)
    chrom,ix=np.unique(d.chrom,return_inverse=True)
    num=np.zeros((len(chrom),4))
    np.add.at(num,ix,obs)
    if len(chrom)<=5:
        pop=np.array(list(product(range(len(chrom)),repeat=len(chrom))))
        boot=num[pop].sum(axis=1)
    else:
        draws=np.random.default_rng(551944).multinomial(len(chrom),np.ones(len(chrom))/len(chrom),size=b)
        boot=draws@num
    boot=boot[(boot[:,1]>0)&(boot[:,3]>0)]
    p=boot[:,0]/boot[:,1];r=boot[:,2]/boot[:,3]
    valid=p+r>0
    ci=np.quantile(p-r,[.025,.975])
    if valid.any():
        v=p[valid]/(p[valid]+r[valid])
        lo,hi=np.quantile(v,[.025,.975],method='inverted_cdf')
        low=lo/(1-lo) if lo<1 else np.inf
        high=hi/(1-hi) if hi<1 else np.inf
    else:low=high=np.nan
    return dict(subset=population,endpoint=endpoint,events_case=int(a),n_case=int(c),events_other=int(h),n_other=int(k),
          case_rate=a/c,other_rate=h/k,diff=a/c-h/k,diff_lo=ci[0],diff_hi=ci[1],rr=a/c/(h/k) if h else np.nan,
          rr_lo=low,rr_hi=high,nchrom=len(chrom),eligible_boot=len(boot),nonzero_boot=int(valid.sum()),
          fraction_events_captured=a/(a+h) if a+h else np.nan,n_case_chr=int((num[:,0]>0).sum()),
          n_other_chr=int((num[:,2]>0).sum()))

def compact(d,pool):
    h=d.early.eq(3)&d.k36.eq(1)
    rows=[]
    for key,k in [('consensus','relative_new'),('above_p10','cross'),('both_halves_p10','cross_both'),
                  ('above_one','GT1'),('above_half','GT05'),('both_halves_positive','positive_both')]:
        rows.append(compare(d,h,d[k],key,pool))
    v=d.old_obs
    if v.sum()>10 and h[v].any() and (~h[v]).any():rows.append(compare(d[v],h[v],d.old_gains[v],'old_ac_significant',pool))
    return rows

def execute():
    rows=[];case_trace=[];grouped=[]
    for use in ['training','holdout','all']:
        d=test_frame(use)
        d,r,med=calibrated(d,use)
        # Read the previously frozen thresholds exactly. Do not relearn on the combined set.
        d=classify(d,'holdout')
        v=read(TAB/f'joint_sites_{use}.tsv.gz')
        assert d.landmark.equals(v.landmark) and d.early.equals(v.early) and d.k36.equals(v.k36)
        rows+=compact(d,use)
        high=d.early.eq(3)&d.k36.eq(1)
        for name,z in d.groupby('chrom'):
            case=high.loc[z.index]
            grouped.append(dict(scope=use,chrom=name,n=len(z),n_case=case.sum(),events_case=z.relative_new[case].sum(),
                              events_other=z.relative_new[~case].sum(),p10_case=z.cross[case].sum(),p10_other=z.cross[~case].sum()))
        if use!='all':continue
        def overlap(width,k):return overlap_mask(center_window(d,width),bed(PATHS[k]))
        for w in (401,1001,4001,10001):
            y=overlap(w,'epi_me3')
            z=overlap(w,'epi_me3_mut')
            rows.append(compare(d[~y],high[~y],z[~y],'mutant_consensus_at_window',str(w)))
        # Alternative ascertainments use the same thresholds and retain all sites qualifying for that definition.
        a=read_panel(use='all')
        a=classify(calibrated(a,'all')[0],'holdout')
        gain=a.direction.eq('gain')&~a.epi_me3
        for nm,sel in [('broad_active',a.epi_ac),('independent_ac',a.normal_ac),('public_ac',a.ext_ac_P60.eq(2)),
                        ('active_hmm',a.wt_active_enh|a.wt_active_prom),('independent_DHS',a.ext_dhs_P60.ge(2))]:
            rows+=compact(a[gain&sel],nm)
        for nm,sel in [('no_chr13',d.chrom.ne('chr13')),('no_wide',d.width.le(10000)),('promoter',d.tss_dist.le(2000)),
                       ('distal',d.tss_dist.gt(2000)&~d.cgi),('no_CGI',~d.cgi),('no_P12_peak',~d.P12_me3),
                       ('acetylation_loss',d.ac_loss),('no_me3_10k',~overlap(20001,'epi_me3'))]:
            rows+=compact(d[sel],nm)
        unique=d.assign(bin=d.center//25000).sort_values(['ac_c','center'],ascending=[False,True]).drop_duplicates(['chrom','bin'])
        rows+=compact(unique,'one_per_bin')
        near=counts(center_window(d,8001),point(a[a.direction=='gain']))
        rows+=compact(d[near==1],'isolated')
        # Natural influence of requiring acetylation. Assess identical rule across all gain summits and non-acetylated sites.
        rows+=compact(a[gain],'any_gain')
        rows+=compact(a[gain&~a.epi_ac],'nonactive_gain')
        # Alternative matched K36 labels and earlier-stage split corroboration.
        for name,score in [('P12first',d.e_me3_a_d),('P12second',d.e_me3_b_d)]:
            upper=score.ge(score.quantile(2/3))&d.k36.eq(1)
            for mark in ('relative_new','cross','GT1'):
                rows.append(compare(d,upper,d[mark],mark,name))
        # Use separate H3K36me2 expression, rank and peak-count definitions.
        from count_validation import assay_counts
        c=assay_counts(d)
        f=fetch('ub','local').set_index('row').loc[d.row].reset_index(drop=True)
        from gene_units import add_stats
        tr=add_stats(f)
        options=[('including_S8',tr.k36me2_all_d),('rank',tr.k36me2_rank),('ratio',tr.k36me2_ratio),
                 ('summit_counts',c.k36me2_nos8_ratio),('full_counts',c.k36me2full_nos8_ratio)]
        for name,score in options:
            valid=score.notna()
            upper=score.le(score.quantile(1/3))&d.early.eq(3)
            for mark in ('relative_new','cross','GT1'):
                rows.append(compare(d[valid],upper[valid],d.loc[valid,mark],mark,name))
        # Full denominator of new consensus peaks, including locus and annotation clues.
        e=d[d.relative_new].copy()
        e['joint']=high.loc[e.index]
        ref=read(OUT/'genes.tsv.gz')
        for i in e.index:
            g=ref[ref.chrom.eq(e.at[i,'chrom'])]
            p=e.at[i,'center']
            x=g[(g.start<=p)&(g.end>p)]
            e.loc[i,'body_names']=','.join(sorted(x.name))
            j=(g.tss-p).abs().idxmin()
            e.loc[i,'nearest_name']=g.at[j,'name']
            e.loc[i,'nearest_bp']=abs(p-g.at[j,'tss'])
        selected=['landmark','chrom','center','held','body_names','nearest_name','nearest_bp','joint','early','k36',
                  'e_me3_d','me3_d','ref_ctrl','ref_mut','ub_d','ac_d','atac_d','ring_d','k36me2_d','k36me3_d','rna_cov_change',
                  'pc_d','sum_d','hmc_d','cgi','cross','cross_both']
        write(e[selected].sort_values(['chrom','center']),TAB/'acquired_peaks.tsv')
    out=pd.DataFrame(rows)
    write(out,TAB/'event_rates.tsv')
    write(pd.DataFrame(grouped),TAB/'event_chromosomes.tsv')
    print(out[out.endpoint.isin(['consensus','mutant_consensus_at_window'])][['subset','events_case','n_case','events_other','n_other','rr','rr_lo','rr_hi']].round(3).to_string(index=False))
if __name__=='__main__':execute()
