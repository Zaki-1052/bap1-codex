# investigations/contacts/code/panel_direction.py
"""Reconstruct source Figure 4G, test fold direction and export corrected assignments."""
from common import *
import pyBigWig
from scipy.stats import spearmanr
import shutil
import json

def inspect(age, orig):
    tp='P12' if age=='P13' else 'adult'
    fn=MARKS/f'{tp}_H3K27me3_annotated.xlsx'
    columns=['seqnames','start','end','Peak_Start','Peak_End','Conc_mut','Conc_ctrl','Fold','FDR']
    tabs=pd.read_excel(fn,sheet_name=['Output','Upregulated','Downregulated'],usecols=columns)
    d=tabs['Output'].rename(columns={'seqnames':'chrom'})
    assert d[['Fold','Conc_mut','Conc_ctrl','FDR']].notna().all().all()
    for tab,sign in [('Upregulated',1),('Downregulated',-1)]:
        z=tabs[tab]
        assert (z.Fold*sign>0).all()
        print(age,tab,len(z),'rows. All Fold signs =',sign)
    print(age,'workbook',len(d),'peaks',d.groupby([d.Fold>0,d.FDR<0.05]).size().to_dict())
    d=d.loc[d.chrom.isin(AUTOS)].copy().reset_index(drop=True)
    d['mid']=((d.start+d.end)//2).astype(int)
    d['b25']=d.mid//25000*25000
    d['dconc']=d.Conc_mut-d.Conc_ctrl
    d['significance']=np.where(d.FDR<.05,'FDR<0.05','other')
    d['timepoint']=age
    # Retain the source's one-based summit-to-bin rule only for reproducing
    # the plotted panel. Convert the full peak to BED for mask sensitivity.
    full=d[['chrom','Peak_Start','Peak_End']].rename(columns={'Peak_Start':'start','Peak_End':'end'})
    d['clean']=clear(full.assign(start=full.start-1))
    d['b25_bed']=(d.mid-1)//25000*25000
    print(age,'summit bin differs from source after BED conversion',
          int((d.b25_bed!=d.b25).sum()),'significant',int(((d.b25_bed!=d.b25)&(d.FDR<.05)).sum()))
    # start/end refer to 401-bp summit intervals. Convert their left edge to BED.
    regions=d[['chrom','start','end']].assign(start=d.start-1)
    assert (regions.end-regions.start==401).all()
    paths=[fn,homer_file(age)]
    for cond in ['ctrl','mut']:
        bw=merged_bw(age,'H3K27me3',cond)
        paths.append(bw)
        d[f'bw_{cond}'],d[f'covered_{cond}']=track_values(regions,bw)
        # Compare the genome-wide integration routine with libBigWig at 120 sites.
        with pyBigWig.open(str(bw)) as w:
            for i in np.random.default_rng(7032).choice(len(regions),120,replace=False):
                c,s,e=regions.loc[i,['chrom','start','end']].to_list()
                v=w.values(c,int(s),int(e),numpy=True)
                check=np.nansum(v.astype('float64'))/(e-s)
                np.testing.assert_allclose(check,d.loc[i,f'bw_{cond}'],atol=1e-7,rtol=1e-6)
    d['dbw']=d.bw_mut-d.bw_ctrl
    summary=[]
    for name,subset in [('all',d),('FDR<0.05',d.loc[d.FDR<.05]),('FDR<0.05,clean',d.loc[(d.FDR<.05)&d.clean])]:
        for measure in ['dconc','dbw']:
            z=subset.loc[subset.Fold.ne(0)&subset[measure].ne(0)]
            concord=(np.sign(z.Fold)==np.sign(z[measure])).sum()
            rec={'timepoint':age,'subset':name,'measure':measure,'n':len(subset),'nonzero':len(z),
                 'spearman':spearmanr(subset.Fold,subset[measure]).statistic,'same_sign':int(concord),
                 'fraction_same_sign':concord/len(z)}
            print(rec)
            summary.append(rec)
    pc=homer(age).rename(columns={'start':'b25','ctrl':'PC1_ctrl'})
    peaks=d.loc[d.FDR<.05].merge(pc[['chrom','b25','PC1_ctrl']],on=['chrom','b25'],validate='many_to_one')
    bins=peaks.groupby(['chrom','b25'],as_index=False).agg(
        Fold=('Fold','mean'),FDR=('FDR','min'),PC1_ctrl=('PC1_ctrl','first'),
        n_peaks=('Fold','size'),min_fold=('Fold','min'),max_fold=('Fold','max'))
    bins=bins.rename(columns={'b25':'start'})
    bins['end']=bins.start+25000
    bins['mixed']=(bins.min_fold<0)&(bins.max_fold>0)
    bins['clean']=clear(bins)
    bins['timepoint']=age
    bins['corrected_direction']=np.where(bins.Fold>0,'gain','loss')
    check=orig.loc[orig.timepoint.eq(age)].merge(bins,on=['chrom','start','end','timepoint'],
                                                suffixes=['_source',''],validate='one_to_one',how='outer',indicator=True)
    assert (check._merge=='both').all()
    for col in ['Fold','FDR','PC1_ctrl','n_peaks']:
        np.testing.assert_allclose(check[col+'_source'],check[col],rtol=1e-9,atol=1e-12)
    assert check.direction.isin(['up','down']).all() and check.Fold.ne(0).all()
    bins['source_direction']=bins.merge(
        orig[['chrom','start','end','timepoint','direction']],
        on=['chrom','start','end','timepoint'],how='left',validate='one_to_one')['direction'].to_numpy()
    print(age,'source vs corrected',pd.crosstab(check.direction,check.corrected_direction))
    return paths,d,bins,summary

def main():
    info()
    origfile=F4/'results/F4G_k27me3_pc1_by_cko_direction.csv'
    orig=pd.read_csv(origfile)
    paths=[origfile,F4/'scripts/stage_fig4_data.py', F4/'Figure4_plot.ipynb',F4/'README.md',
           F4/'figures/F4G_k27me3_pc1_by_cko_direction.pdf']
    frames=[];summaries=[];peaks=[]
    for age in AGES:
        f,p,bins,summary=inspect(age,orig)
        paths.extend(f); frames.append(bins); summaries.extend(summary); peaks.append(p)
    d=pd.concat(frames,ignore_index=True)
    # The original export reversed every label. The revised export corrected every label.
    # Reject partial mismatches. Never derive the source label from the reconstructed sign.
    agrees=d.source_direction.eq('up').eq(d.Fold.gt(0))
    assert agrees.all() or (~agrees).all(), 'Inconsistent labeling of Figure 4G'
    revised=bool(agrees.all())
    print('4G source labels', 'corrected' if revised else 'historical, reversed')
    s=[]
    for label,d0 in [('exact_source',d),('clean_nonmixed',d[d.clean&~d.mixed])]:
        for (tp,g),q in d0.groupby(['timepoint','corrected_direction'],sort=False):
            s.append({'timepoint':tp,'population':label,'corrected_direction':g,'source_direction':q.source_direction.iloc[0],
                      'n_bins':len(q),'n_peaks':q.n_peaks.sum(),'n_mixed':q.mixed.sum(),
                      'n_positive_PC1':(q.PC1_ctrl>0).sum(),'positive_fraction':(q.PC1_ctrl>0).mean(),
                      'median_PC1':q.PC1_ctrl.median(),'q25_PC1':q.PC1_ctrl.quantile(.25),
                      'q75_PC1':q.PC1_ctrl.quantile(.75)})
    print(pd.DataFrame(s).to_string(index=False))
    tsv(pd.concat(peaks,ignore_index=True),'direction_peaks.tsv.gz')
    tsv(d,'direction_bins.tsv.gz')
    tsv(pd.DataFrame(summaries),'direction_checks.tsv')
    tsv(pd.DataFrame(s),'direction_summary.tsv')
    file_index(paths,'direction_files.tsv')
    src=ROOT/'source'
    src.mkdir(exist_ok=True)
    shutil.copy2(paths[4],src/('panel_G_revised.pdf' if revised else 'panel_G_original.pdf'))
    # Extract just the relevant cells for review. No execution of source notebooks.
    cells=json.loads(paths[2].read_text())['cells']
    lines=['# Source extracts. Figure4_development, panel G. For review only.']
    for f,nums in [(paths[1],range(64,91)),(paths[3],range(32,38))]:
        lines.append(str(f))
        lines.extend(f'{i:4d} {t}' for i,t in enumerate(f.read_text().splitlines(),1) if i in nums)
    for i,c in enumerate(cells):
        s=''.join(c['source'])
        if 'F4G_k27me3' in s or 'Fold = log₂(control/cKO)' in s:
            lines.extend([str(paths[2])+f' cell index {i}',s])
    (src/('panel_G_revised_excerpts.txt' if revised else 'panel_G_excerpts.txt')).write_text('\n'.join(lines)+'\n')

if __name__=='__main__': main()
