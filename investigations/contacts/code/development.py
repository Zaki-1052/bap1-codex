# investigations/contacts/code/development.py
"""Check the original 25 kb / 100 kb definitions and make an age-linked PC1 table."""
from common import *
import bioframe as bf
from scipy.stats import spearmanr
import shutil
K4={'P13':PEAKS/'P12/P12_K27me3_ctrl.bed','adult':PEAKS/'Epi/K27me3_ctrl.bed'}
KAC={'P13':PEAKS/'P12/P12_K27ac_ctrl.bed','adult':PEAKS/'Epi/K27ac_ctrl.bed'}
H2A={'P13':PEAKS/'P12/P12_K119ub_ctrl.bed','adult':PEAKS/'Epi/K119ub_ctrl_v3.bed'}
F4H=F4/'results/F4H_k27me3_bothage_flip.csv'
F4I=F4/'results/F4I_flip_loci_master.csv'
KEY=['chrom','start','end']

def ptable():
    arr=[]
    for age in AGES:
        pc=homer(age).drop(columns=['Difference']).copy()
        pc=pc.rename(columns={c:age+'_'+c for c in pc.columns if c not in KEY})
        arr.append(pc)
    d=arr[0].merge(arr[1],on=KEY,how='inner',validate='one_to_one')
    d=d.sort_values(['chrom','start']).reset_index(drop=True)
    assert d.notna().all().all()
    d['b100']=d.start//100000
    d['clean']=clear(d)
    d['block']=d.chrom+'_'+(d.start//5000000).astype(str)
    print(len(d),'shared bins. Clean:',d.clean.sum())
    for marker,files in [('me3',K4),('ac',KAC),('ub',H2A)]:
        beds={age:read_bed(f) for age,f in files.items()}
        for age,bed in beds.items():
            # Legacy scripts used floor(end/25000) as inclusive bin.
            d[f'{age}_{marker}_original']=~clear(d,bed.assign(end=bed.end+1))
            d[f'{age}_{marker}_bp']=bf.coverage(d[KEY],bed)['coverage'].to_numpy()
        overlapping=bf.overlap(beds['P13'],beds['adult'],how='inner',return_overlap=True)
        shared=overlapping[['chrom','overlap_start','overlap_end']].copy()
        shared.columns=KEY
        d[f'{marker}_shared_bp']=bf.coverage(d[KEY],shared)['coverage'].to_numpy()
    d['both_old']=d.P13_me3_original&d.adult_me3_original
    d['both']=(d.P13_me3_bp>0)&(d.adult_me3_bp>0)
    d['never']=(d.P13_me3_bp==0)&(d.adult_me3_bp==0)
    d['shared']=d.me3_shared_bp>0
    d['flip']=(d.P13_ctrl>0)&(d.adult_ctrl<0)
    d['held']=d.adult_change>.2
    d['in_A']=d.adult_mut>0
    d['did']=d.adult_change-d.P13_change
    genes=pd.read_csv(ABC/'reference/mm10_tss.bed',sep='\t').rename(columns={'#chr':'chrom'})
    d['ntss']=bf.count_overlaps(d[KEY],genes)['count'].to_numpy()
    for age in ['adult','P12']:
        for mark in ['H2AK119ub','H3K27me3','H3K27ac']:
            y=pd.read_parquet(CACHE/f'peaks_{age}_{mark}.parquet')
            y=y.loc[y.clean].assign(start=(y.loc[y.clean,'mid']//25000)*25000)
            x=y.groupby(['chrom','start']).agg(fold=('Fold','mean'),ctrl=('Conc_ctrl','mean'),n=('Fold','size')).reset_index()
            x=x.rename(columns={s:f'{age}_{mark}_{s}' for s in ['fold','ctrl','n']})
            d=d.merge(x,on=['chrom','start'],how='left',validate='one_to_one')
    return d

def legacy(d):
    h=pd.read_csv(F4H)
    i=pd.read_csv(F4I)
    expected=d[d.both_old].merge(h,on=['chrom','start'],how='outer',validate='one_to_one',indicator=True)
    assert expected._merge.eq('both').all()
    for f,g in [('P13_ctrl','p13_WT'),('adult_ctrl','adult_WT')]:
        np.testing.assert_allclose(expected[f],expected[g],atol=1.e-10)
    assert (expected.flip_AtoB==expected.flip).all()
    v=expected[expected.flip].copy()
    print('source bins, flips, held, in A',len(expected),len(v),v.held.sum(),v.in_A.sum())
    grouped=v.groupby(['chrom','b100']).agg(
        dpc=('adult_change','mean'),early=('P13_change','mean'),
        early_ctrl=('P13_ctrl','mean'),adult_ctrl=('adult_ctrl','mean'),
        adult_mut=('adult_mut','mean'),n_flip=('start','size'),shared=('shared','mean')).reset_index()
    q=i.merge(grouped,on=['chrom','b100'],how='outer',validate='one_to_one',indicator=True)
    print('100kb merge',q._merge.value_counts())
    assert q._merge.eq('both').all()
    np.testing.assert_allclose(q.dpc,q.dPC1_KO,atol=1e-10)
    print('source labels vs recompute',pd.crosstab(q.grp,np.select([q.dpc>.2,q.dpc<0],['held','flips'],default='mid')))
    print(q.groupby('grp').dpc.agg(['count','mean','min','max']))
    print('RNA n records',q.log2FoldChange.notna().sum(),'n distinct genes',q[q.log2FoldChange.notna()].gene.nunique())
    print('rho dpc vs RNA',spearmanr(q.dpc,q.log2FoldChange,nan_policy='omit'))
    print('rho dpc vs transA',spearmanr(q.dpc,q.dTransA_KO,nan_policy='omit'))
    print('rho dpc vs local marks',[(c,q.dpc.corr(q[c],method='spearman')) for c in ['dK27ac','dK27me3','dK119ub']])
    print('held threshold vs still A',pd.crosstab(v.held,v.in_A))
    print('25kb overlap by age',pd.crosstab(v.held,v.shared))
    print('Binning and coverage',v[['me3_shared_bp','P13_me3_bp','adult_me3_bp']].describe())
    tsv(q.drop(columns='_merge'),'original_loci_check.tsv.gz')
    summary=[]
    for group,which in [('original',d.both_old),('half_open',d.both),('clean',d.both&d.clean),
                        ('overlap',d.shared&d.clean),('different_intervals',d.both&~d.shared&d.clean),
                        ('unmarked',d.never&d.clean),('all_usable',d.clean)]:
        for trajectory,label in [((d.P13_ctrl>0)&(d.adult_ctrl<0),'AB'),
                                 ((d.P13_ctrl<0)&(d.adult_ctrl>0),'BA'),
                                 ((d.P13_ctrl>0)&(d.adult_ctrl>0),'AA'),
                                 ((d.P13_ctrl<0)&(d.adult_ctrl<0),'BB')]:
            s=d[which&trajectory]
            summary.append([group,label,int(which.sum()),len(s),s.groupby(['chrom','b100']).ngroups,
                s.block.nunique(),s.shared.sum(),s.held.sum(),s.in_A.sum(),(s.in_A&s.held).sum(),
                s.P13_ctrl.mean(),s.P13_mut.mean(),s.adult_ctrl.mean(),s.adult_mut.mean(),
                s.P13_change.mean(),s.adult_change.mean(),s.did.mean(),s.did.median()])
    tab=pd.DataFrame(summary,columns=['group','trajectory','candidate_bins','n_bins','n_100kb','n_5Mb','n_shared_bp',
          'n_dpc_over_0.2','n_mutant_A','n_mutant_A_and_dpc_over_0.2','early_control','early_mutant','adult_control',
          'adult_mutant','early_shift','adult_shift','interaction','median_interaction'])
    print(tab.query("trajectory=='AB'").round(4).to_string(index=False))
    tsv(tab,'original_trajectories.tsv')

def main():
    info()
    d=ptable()
    legacy(d)
    d.to_parquet(CACHE/'pc1_bins.parquet',index=False)
    tsv(d[d.both_old&d.flip],'original_flip_bins.tsv.gz')
    paths=[F4H,F4I,F4/'scripts/stage_fig4_data.py',F4/'scripts/blunt_vs_transA.py',
           F4/'scripts/held_in_A_derivation.py',F4/'STALLED_SILENCING_ANALYSIS.md']
    paths.extend([homer_file(age) for age in AGES])
    paths.extend([*K4.values(),*KAC.values(),*H2A.values()])
    file_index(paths,'development_files.tsv')
    shutil.copyfile(F4I,ROOT/'source'/'panel_I_original.csv')
if __name__=='__main__': main()
