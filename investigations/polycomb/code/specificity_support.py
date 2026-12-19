# investigations/polycomb/code/specificity_support.py
"""Check whether the atypical H3K36me3 pattern survives stricter RNA masks and native peak calls."""
from specificity import *
from scipy.stats import spearmanr

def legacy_peaks(a):
    folder=M/'peaks/H3K36me3/seacr'
    files=[]
    for gt in ['ctrl','mut']:
        hits=[]
        for idx,s in enumerate(tracknames('k36me3',gt),1):
            r=LIB[LIB.track==s].iloc[0]
            p=folder/r.relative.removeprefix('sorted_').replace('.bam_norm_rnorm.bw','_treat.stringent.sort_subtracted.bed')
            q=bed(p)
            assert p.exists() and len(q)>0
            files.append([gt,idx,str(p),p.stat().st_size,len(q),hash_file(p)])
            hits.append(overlap_mask(a,q))
        a[gt+'_peaks']=np.stack(hits,axis=1).sum(axis=1)
    write(pd.DataFrame(files,columns=['gt','rep','path','bytes','n','sha256']),TAB/'specificity_peak_files.tsv')
    d=read(RET/'k36me3_dba.tsv.gz')
    center=d.assign(center=(d.start+d.end)//2)
    i,j=find_overlaps(a,point(center)).T
    a['n_k36me3_summits']=np.bincount(i,minlength=len(a))
    for gt in ['ctrl','mut']:
        cols=[k for k in d if gt in k]
        assert len(cols)==6
        raw=d[cols].mean(axis=1)
        a[gt+'_dba_sum']=np.bincount(i,weights=raw.to_numpy()[j],minlength=len(a))
    return a

def select():
    d=read(TAB/'laas_all_regions.tsv.gz',low_memory=False)
    d['key']=d.landmark+'_'+d.part
    a=d[d.quiet|d.expressed_3|d.expressed_5|d.both|d.new_only|d.ring_only].reset_index(drop=True)
    b=read(TAB/'quiet_rna_counts.tsv.gz',low_memory=False)
    q=b.groupby('key')[['any','primary','unique','mapq30','spliced']].sum()
    assert q.index.is_unique and set(q.index)==set(a.key)
    a=a.merge(q,left_on='key',right_index=True,validate='one_to_one')
    assert a[a.quiet].n_read_max.eq(0).all()
    return legacy_peaks(a)

def runs():
    d=select()
    refs=d.expressed_3
    rows=[];corr=[];pks=[];curves=[]
    for strict,clean in [('full',np.ones(len(d),bool)),('no_unique',d['unique'].eq(0)),('no_read',d['any'].eq(0))]:
        keep=d.quiet&clean
        q=d[keep]
        for assay in ['ctrl','mut','P21','P7']:
            mode='CUT' if assay in ['ctrl','mut'] else 'IP'
            for a in ['H3K36me3','H3K36me2']:
                v=assay+'_'+a+'_'+mode
                for k in ['ctrl_H3K27me3_CUT','mut_H3K27me3_CUT','P21_H3K27me3_IP','P21_H3K27me3_adj','P7_H3K27me3_adj']:
                    corr.append([strict,assay,a,k,len(q),spearmanr(q[v],q[k]).statistic])
                # Use an external reference to define deciles without any lab signal.
                s=q.P21_H3K27me3_IP
                cut=np.quantile(s,np.arange(1,10)/10)
                groups=np.searchsorted(cut,s)+1
                for j in range(1,11):
                    part=q.loc[groups==j]
                    f=d.loc[refs,v].mean()
                    curves.append([strict,assay,a,j,len(part),part.P21_H3K27me3_IP.mean(),part[v].mean(),f,part[v].mean()/f])
                for subset in ['quiet','both_upper_quartile','wt_high','wt_low','p21_high','p21_low']:
                    u=d[keep&d[subset]]
                    f=d.loc[refs,v].mean()
                    rows.append([strict,assay,a,subset,len(u),u[v].mean(),f,u[v].mean()/f,u[v].median()/d.loc[refs,v].median()])
        for subset in ['quiet','both_upper_quartile','wt_high','wt_low','p21_high','p21_low','expressed_3','both','new_only','ring_only']:
            if subset in ['expressed_3','both','new_only','ring_only']:
                if strict!='full':continue
                u=d[d[subset]]
            else:u=d[keep&d[subset]]
            for gt in ['ctrl','mut']:
                peek=u[gt+'_peaks']
                pks.append([strict,gt,subset,len(u),peek.ge(1).sum(),peek.ge(2).sum(),peek.ge(3).sum(),peek.ge(5).sum(),
                            u.n_k36me3_summits.gt(0).sum(),u.n_k36me3_summits.sum(),u[gt+'_dba_sum'].sum()])
    z=pd.DataFrame(rows,columns=['strict','cohort','mark','subset','n','mean','ref_mean','ratio_of_means','ratio_of_medians'])
    w=pd.DataFrame(corr,columns=['strict','cohort','mark','K27','n','rho'])
    t=pd.DataFrame(pks,columns=['strict','gt','subset','n','one','two','three','five','has_DBA','n_summits','sum_pooled_scores'])
    c=pd.DataFrame(curves,columns=['strict','cohort','mark','decile','n','K27','K36','reference','relative'])
    for key,x in [('strict_ratios',z),('strict_correlations',w),('strict_peaks',t),('P21_gradients',c),('strict_regions',d)]:
        write(x,TAB/f'specificity_{key}.tsv.gz')
    print(z[z['subset'].eq('both_upper_quartile')&z.mark.eq('H3K36me3')].round(4).to_string(index=False))
    print(t[t.strict.eq('full')].round(3).to_string(index=False))
if __name__=='__main__':runs()
