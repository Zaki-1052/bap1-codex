# investigations/polycomb/code/extra_peaks.py
"""Assess older P56 peak files outside the current H3K27ac and H3K27me3 samplesheets."""
from helpers import *
from measure import get_signal,binned_average

def run():
    samples=read(TAB/'plot_sources.tsv')
    shift=samples.path.str.contains('/230927_')
    assert (samples.sheet_rep.isna()==(shift&samples.mark.isin(['ac','me3']))).all()
    panels=[]
    for r in samples.itertuples(index=False):
        assert r.sha256==hash_file(r.path)
        v=read(r.path,header=None,usecols=range(5),names=[*COLUMNS,'integral','height'])
        v=clean(v[v.chrom.isin(AUTO)])
        v=v.loc[v.clean].copy()
        v['center']=(v.start+v.end-1)//2
        v['width']=v.end-v.start
        v['density']=v.integral/v.width
        assert v.width.min()>0 and v.density.min()>0
        panels.append(v.assign(file=Path(r.path).name,mark=r.mark,condition=r.gt,
                               listed=pd.notna(r.sheet_rep),p56=Path(r.path).name.startswith('230927_')))
    q=pd.concat(panels,ignore_index=True)
    for key in ('normal_ac','normal_me3','epi_ac','epi_me3','P60_ac','P60_me3'):
        q[key]=overlap_mask(point(q),bed(PATHS[key]))
    report=[]
    for file,g in q.groupby('file'):
        a=g.iloc[0]
        row=dict(file=file,mark=a.mark,condition=a.condition,listed=a.listed,p56=a.p56,
                 peaks=len(g),median_width=g.width.median(),bases=g.width.sum())
        for x in ('normal','epi','P60'):
            row[x+'_ac_only']=(g[x+'_ac']&~g[x+'_me3']).sum()
            row[x+'_me3_only']=(~g[x+'_ac']&g[x+'_me3']).sum()
            row[x+'_both']=(g[x+'_ac']&g[x+'_me3']).sum()
        report.append(row)
    profile=pd.DataFrame(report)
    write(profile,TAB/'extra_profile.tsv')
    print(profile.groupby(['mark','p56','listed'])[['peaks','normal_ac_only','normal_me3_only']].sum())
    x=q[q.p56].reset_index(drop=True)
    marks=['ac','me3','ub','atac','ring','k27me1','k4']
    trace=[]; per_sample=[]
    for mark in marks:
        for gt in ('ctrl','mut'):
            k=tracknames(mark,gt)
            each=np.empty((len(x),len(k)))
            for c,j in x.groupby('chrom').indices.items():
                z=x.iloc[j]
                for i,track in enumerate(k):
                    each[j,i]=binned_average(get_signal(c,track),z.start.to_numpy(),z.end.to_numpy())
            for file,j in x.groupby('file').indices.items():
                y=x.iloc[j]
                target=each[j].mean(axis=1)
                a=y.iloc[0]
                if mark in ('ub','me3','ac'):
                    subset=(y.width.ge(400)&y.chrom.isin(['chr1','chr2','chr5','chr8','chr16'])).to_numpy()
                    # Compare with the same subsets used for the samplesheet fingerprints.
                    z=np.log2(np.maximum(1.e-3,each[j][subset,:])).mean(axis=1)
                    for col,key in enumerate(k):
                        ans=each[j][subset,col];dens=y.density.to_numpy()[subset]
                        per_sample.append(dict(file=file,mark=a.mark,condition=a.condition,signal=mark,genotype=gt,
                               track=key,n=len(z),rho=st.spearmanr(dens,ans).statistic,
                               residual=st.pearsonr(np.log2(dens)-z,np.log2(np.maximum(1.e-3,ans))-z).statistic))
                trace.append(dict(file=file,mark=a.mark,condition=a.condition,signal=mark,genotype=gt,
                               n=len(y),rho=st.spearmanr(y.density,target).statistic,
                               mean_track=target.mean(),median_track=np.median(target)))
    detail=pd.DataFrame(per_sample)
    prev=read(TAB/'plot_correlations.tsv').rename(columns={'plot':'track'})
    check=detail[detail.mark==detail.signal].merge(prev,on=['file','track'],validate='1:1')
    assert len(check)==len(detail[detail.mark==detail.signal])
    np.testing.assert_allclose(check.rho_x,check.rho_y)
    # The original z baseline uses the file genotype. Here z follows the genotype of the track.
    same=check[check.condition_x==check.genotype]
    np.testing.assert_allclose(same.residual,same.residual_r)
    write(detail,TAB/'extra_library.tsv')
    print(detail.sort_values('rho',ascending=False).drop_duplicates('file').round(3).to_string(index=False))
    corr=pd.DataFrame(trace)
    write(corr,TAB/'extra_correlations.tsv')
    print(corr[corr.genotype==corr.condition].pivot(index=['mark','condition'],columns='signal',values='rho').round(3))

if __name__=='__main__':run()
