# investigations/contacts/code/annotations.py
"""Annotate promoters, candidate peaks and 5 kb bins independently of RNA direction."""
from common import *
from raw_maps import chromsizes
from scipy.stats import spearmanr
import bioframe as bf

def peak_table(age,mark):
    fn=MARKS/f'{age}_{mark}_annotated.xlsx'
    before=fn.stat().st_mtime_ns
    cache=CACHE/f'peaks_{age}_{mark}.parquet'
    cols=['Peak_Chr','Peak_Start','Peak_End','start','end','Conc_ctrl','Conc_mut','Fold','FDR']
    d=pd.read_excel(fn,usecols=cols)
    assert before==fn.stat().st_mtime_ns
    d=d.rename(columns={'Peak_Chr':'chrom','start':'summit_s','end':'summit_e',
                        'Peak_Start':'start','Peak_End':'end'})
    d=d[d.chrom.isin(AUTOS)].copy()
    d['start']-=1
    d['mid']=((d.summit_s-1+d.summit_e)//2).astype(int)
    d['clean']=clear(d)
    assert (d.end>d.start).all()
    rho=spearmanr(d.Fold, d.Conc_mut-d.Conc_ctrl).statistic
    print(age,mark,len(d),'autosomal peaks, clean',d.clean.sum(),'rho Fold vs conc_mut-conc_ctrl',rho)
    assert rho>.9 and not d.isna().any().any()
    d.to_parquet(cache,index=False)
    return d[d.clean].copy()

def mark_by_region(regions,peaks,label):
    """Mean fold across overlapping peaks, no selection by significance or direction."""
    intervals=regions[['chrom','start','end']].reset_index(drop=True)
    intervals['id']=np.arange(len(intervals))
    overlaps=bf.overlap(intervals,peaks[['chrom','start','end','Conc_ctrl','Fold']],how='inner')
    q=overlaps.groupby('id').agg(n=('Fold_','size'),ctrl=('Conc_ctrl_','mean'),change=('Fold_','mean'))
    q=q.reindex(intervals.index).fillna(0)
    q.columns=[f'{label}_{c}' for c in q]
    return q

def bin_signals(e,b):
    positions=pd.MultiIndex.from_frame(b[['chrom','bin']])
    assigned=e.assign(bin=e.ebin)
    fields=['act_wt','act_ko','atac_wt','atac_ko','ac_wt','ac_ko']
    fields += [f'ac{i}_{c}' for c in ['wt','ko'] for i in range(1,6)]
    for typ,good in [('prom',e['class'].eq('promoter')),('reg',e['class'].ne('promoter')),
                     ('strict',e['class'].ne('promoter')&e.away_tss),
                     ('intergenic',e['class'].eq('intergenic')&e.away_tss)]:
        z=assigned.loc[e.clean&good].groupby(['chrom','bin'])
        data=z[fields].sum().reindex(positions).fillna(0)
        for f in (fields if typ=='reg' else fields[:2]):
            b[f'{typ}_{f}']=data[f].to_numpy()
        b[f'{typ}_n']=z.size().reindex(positions).fillna(0).to_numpy(dtype=int)
    return b

def promoter_coverage(g,e):
    """Aggregate activity near a TSS by element midpoint. Skip the promoter class."""
    e=e.loc[e.clean&e['class'].ne('promoter')].copy()
    pp=g[['chrom','tss']].assign(id=np.arange(len(g)),start=g.tss-20000,end=g.tss+20001)
    v=bf.overlap(pp,e.assign(start=e.mid,end=e.mid+1),how='inner')
    v=v.loc[(v.mid_-v.tss).abs()<20000]
    agg=v.groupby('id').agg(local_n=('mid_','size'),
            local_ac_wt=('ac_wt_','sum'),local_ac_ko=('ac_ko_','sum'),
            local_atac_wt=('atac_wt_','sum'),local_atac_ko=('atac_ko_','sum'),
            local_act_wt=('act_wt_','sum'),local_act_ko=('act_ko_','sum'))
    return agg.reindex(g.index).fillna(0)

def main():
    info()
    g=pd.read_parquet(CACHE/'genes.parquet')
    e=pd.read_parquet(CACHE/'elements.parquet')
    g=g.loc[g.chrom.isin(AUTOS)].reset_index(drop=True)
    e=e.loc[e.chrom.isin(AUTOS)].reset_index(drop=True)
    b=pd.concat([pd.DataFrame({'chrom':c,'start':np.arange(0,n,RES)})
                 for c,n in chromsizes().items()],ignore_index=True)
    b['end']=b.start+RES; b['bin']=b.start//RES
    b['clean']=clear(b)
    b=bin_signals(e,b)
    b['tss_free']=clear(b,pd.read_parquet(CACHE/'transcript_windows.parquet'))
    g['tss_shared']=g.duplicated(['chrom','tbin'],keep=False)
    g['coding_tss_shared']=(g.gene_type.eq('protein_coding').astype(int).groupby([g.chrom,g.tbin]).transform('sum')>1)
    g['adjacent_tss_count']=bf.count_overlaps(g.assign(start=g.tss-50000,end=g.tss+50000),
                                               g.assign(start=g.tss,end=g.tss+1))['count'].to_numpy()-1
    assert (g.adjacent_tss_count>=0).all()
    g=pd.concat([g,promoter_coverage(g,e)],axis=1)
    paths=[]
    for age in AGES:
        pc=homer(age)
        pc['b25']=pc.start//25000
        b25=pc[['chrom','b25','ctrl','change']].rename(columns={'ctrl':f'{age}_pc_wt','change':f'{age}_pc_change'})
        b=b.assign(b25=b.start//25000).merge(b25,on=['chrom','b25'],how='left',validate='many_to_one')
        g=g.assign(b25=g.tss//25000).merge(b25,on=['chrom','b25'],how='left',validate='many_to_one')
        paths.append(homer_file(age))
    promoter=g.assign(start=g.tss-2500,end=g.tss+2500)
    for label,fn in [('ctcf',MAR/'peaks/CTCF.bed'),('k4me3',PEAKS/'Epi/K4me3_ctrl.bed'),
                     ('k27ac',PEAKS/'Epi/K27ac_ctrl.bed'), ('k27me3',PEAKS/'Epi/K27me3_ctrl.bed')]:
        bed=read_bed(fn)
        paths.append(fn)
        for frame,target in [(promoter,g),(b,b)]:
            target[f'{label}_n']=bf.count_overlaps(frame[['chrom','start','end']],bed)['count'].to_numpy()
    for age in ['adult','P12']:
        for mark in ['H2AK119ub','H3K27me3','H3K27ac']+(['ATAC','Ring1B'] if age=='adult' else []):
            d=peak_table(age,mark)
            paths.append(MARKS/f'{age}_{mark}_annotated.xlsx')
            g=pd.concat([g,mark_by_region(promoter,d,f'{age}_prom_{mark}'),
                         mark_by_region(g,d,f'{age}_gene_{mark}')],axis=1)
            if age=='adult':
                b=pd.concat([b,mark_by_region(b,d,f'{age}_bin_{mark}')],axis=1)
    print('primary genes with missing PC1',g.loc[g.primary,['P13_pc_wt','adult_pc_wt']].isna().sum())
    print('5 kb bins',len(b),'clean',b.clean.sum())
    print(b[['reg_n','strict_n','intergenic_n','prom_n']].sum())
    assert not g.name.duplicated().any() and b[['chrom','bin']].duplicated().sum()==0
    assert g.loc[g.primary,'primary'].sum()==10409
    g.to_parquet(CACHE/'annotated_genes.parquet',index=False)
    b.to_parquet(CACHE/'bins.parquet',index=False)
    file_index(paths,'annotation_files.tsv')

if __name__=='__main__': main()
