# investigations/nuclear/validate_reference.py
"""Cross-check day-8 workbook links against observed contacts in released Hi-C maps."""
from network import *
from scipy.stats import spearmanr,pearsonr

def locus_summary(bins,loc,step):
    # Allow partially masked windows. Retain number of valid bases for every summary.
    ov=bf.overlap(loc[COLUMNS],bins[COLUMNS],how='inner',return_index=True,return_overlap=True)
    hit=ov['index'].to_numpy(int)
    pixel=ov['index_'].to_numpy(int)
    amount=(ov.overlap_end-ov.overlap_start).to_numpy(float)
    w=csr_matrix((amount,(hit,pixel)),shape=(len(loc),len(bins)))
    n=np.asarray(w.sum(axis=1)).ravel()
    good=loc.end.to_numpy()-loc.start.to_numpy()
    assert np.all(n<=good)
    frac=n/good
    out=dict(support=frac)
    for label in ['raw','balanced']:
        for target in ['enh','gene']:
            x=bins[[f'{label}_{k}_{target}' for k in ['observed','expected','conditional','oe']]].to_numpy(float)
            obs,eu,ec,oe=(w@x).T
            for name,num,den in [('uniform',obs,eu),('preference',obs,ec),('oe',oe,n)]:
                out[f'{label}_{name}_{target}']=np.divide(num,den,where=den>0,out=np.full(len(den),np.nan))
    return pd.DataFrame(out)

def corr(x,y):
    ok=np.isfinite(x)&np.isfinite(y)
    a=x[ok];b=y[ok]
    return dict(n=int(ok.sum()),r=pearsonr(a,b).statistic,rho=spearmanr(a,b).statistic,mean_a=a.mean(),mean_b=b.mean())

def main():
    tag='public_unmasked'
    e=read(TAB/'enh_loci.tsv.gz')
    checks=[];rows=[]
    grid=[]
    for j,name in enumerate(IDS[:4]):
        bins=pd.read_parquet(TM/tag/(name+'.parquet'),use_threads=False)
        metric=locus_summary(bins,e,25000)
        grid.append(metric)
        label=['d8_ctrl5j','d8_KD','d14_ctrl5j','d14_KD'][j]
        for col in metric.columns[1:]:
            checks.append(dict(comparison=label,score=col,**corr(e[label],metric[col])))
        rows.append(pd.concat([e[['locus','group']],metric],axis=1).assign(sample=name))
    slopes=[]
    for j,t in [(0,'d8'),(2,'d14')]:
        for col in grid[j].columns[1:]:
            ok=(grid[j][col]>0)&(grid[j+1][col]>0)
            y=np.log2(grid[j+1].loc[ok,col]/grid[j].loc[ok,col])
            checks.append(dict(comparison=t+'_log2KD',score=col,**corr(e.loc[ok,t+'_log2KD'],y)))
            for g in ['strong','weak','NC']:
                sel=e.loc[ok,'group'].eq(g)
                u=e.loc[ok,t+'_log2KD'][sel]
                slopes.append(dict(comparison=t,score=col,group=g,n=int(sel.sum()),published=u.mean(),
                                      measured=y[sel].mean(),measured_med=y[sel].median(),measured_neg=(y[sel]<0).sum()))
    write(pd.concat(rows,ignore_index=True),TAB/'public_by_locus.tsv.gz',float_format='%.10g')
    d=pd.DataFrame(checks)
    print(d[d.score.str.endswith('_enh')].pivot(index='score',columns='comparison',values='rho').round(3))
    write(d,TAB/'public_check.tsv')
    v=pd.DataFrame(slopes);write(v,TAB/'public_directions.tsv')
    print(v[v.score.eq('balanced_oe_enh')].round(3).to_string(index=False))
    # Verify a source bin directly against all its observed interchromosomal partners.
    checked=[]
    rng=np.random.default_rng(50226)
    for name in IDS[:4]:
        with h5py.File(DATA/(name+'.25000.cool')) as h:
            full,mul,div=load_bins(h,25000,'KR')
            assert div
            ix=h['indexes/bin1_offset'][:]
            weights=h['bins/KR'][:]
            use=np.isfinite(mul)&full.chrom.isin(AUTO)
            annotation0=annotation(full,getsets(),25000)
            centers=np.where(use&(annotation0[:,0]>0))[0]
            reads=pd.read_parquet(TM/tag/(name+'.parquet'),use_threads=False)
            assert full.loc[use,COLUMNS].reset_index(drop=True).equals(reads[COLUMNS])
            # chr1 is first in each public source, so all trans contacts incident to this
            # reference bin occupy its own row of the upper triangular matrix.
            c='chr1'
            assert full.chrom.iat[0]==c
            selected=centers[full.chrom.iloc[centers].eq(c)]
            idx=int(rng.choice(selected))
            pix=h['pixels']
            sl=slice(ix[idx],ix[idx+1])
            ids=pix['bin2_id'][sl]
            areas=annotation0[ids,0]*(use[ids].to_numpy()&full.chrom.iloc[ids].ne(c).to_numpy())
            count=pix['count'][sl]
            q=areas>0
            expected=np.sum(count[q]*areas[q])
            w=count[q]/weights[idx]/weights[ids[q]]*areas[q]
            measured=w.sum()
            row=reads[reads.chrom.eq(c)&reads.start.eq(full.start.iloc[idx])].iloc[0]
            np.testing.assert_allclose(expected,row.raw_observed_enh,rtol=1.e-8)
            factor=np.nanmedian((1./weights[use]))**2
            np.testing.assert_allclose(measured/factor,row.balanced_observed_enh,rtol=1.e-8)
            checked.append(dict(sample=name,chrom=c,bin_id=idx,raw=expected,balanced=measured/factor))
    write(pd.DataFrame(checked),TAB/'public_pixels.tsv')
if __name__=='__main__':main()

