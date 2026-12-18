# investigations/contacts/code/direction_figure.py
"""Check directions from sample data and render a replacement for the source Figure 4G."""
from common import *
import matplotlib as mpl
import matplotlib.pyplot as plt
from scipy.stats import spearmanr
from matplotlib.lines import Line2D

def validate_pc1():
    import bioframe as bf
    rows=[]
    genes=pd.read_csv(ABC/'reference/mm10_tss.bed',sep='\t').rename(columns={'#chr':'chrom'})
    for age,rel in zip(AGES,['P12/P12_K27ac_ctrl.bed','Epi/K27ac_ctrl.bed'],strict=True):
        pc=homer(age)
        pc=pc[clear(pc)].copy()
        K27ac=read_bed(PEAKS/rel)
        for assay,reg in [('control K27ac',K27ac),('gene TSS',genes)]:
            pc['density']=bf.count_overlaps(pc[['chrom','start','end']].reset_index(drop=True),reg)['count'].to_numpy()
            for chrom,d in pc.groupby('chrom'):
                for sample in SAMPLES:
                    rows.append((age,sample,chrom,assay,len(d),spearmanr(d[sample],d.density).statistic,
                                 d.loc[d.density>0,sample].median()-d.loc[d.density==0,sample].median()))
    z=pd.DataFrame(rows,columns=['timepoint','sample','chrom','reference','n_bins','spearman','median_diff'])
    print(z.groupby(['timepoint','reference']).spearman.agg(['min','max','count']))
    print('nonpositive correlations\n',z[z.spearman<=0].to_string(index=False))
    tsv(z,'pc1_orientation.tsv')

def early_counts():
    early=LAB/'workdir/DPA/early/261031_P12_K27me3_fullpeak'
    source=early/'261031_P12_K27me3_fullpeak_normalized_counts.csv'
    counts=pd.read_csv(source).rename(columns={'seqnames':'chrom','start':'Peak_Start','end':'Peak_End'})
    assert len(counts)>=25169
    directions=pd.read_csv(OUT/'direction_peaks.tsv.gz',sep='\t').query("timepoint=='P13'")
    d=directions.merge(counts,on=['chrom','Peak_Start','Peak_End'],validate='one_to_one')
    assert len(d)==len(directions)
    d['mean_ctrl']=d[[f'ctrl{i}' for i in range(1,5)]].mean(axis=1)
    d['mean_mut']=d[[f'mut{i}' for i in range(1,5)]].mean(axis=1)
    for g in ['ctrl','mut']:
        err=np.log2(d['mean_'+g])-d['Conc_'+g]
        print('P12',g,'max |log2 normalized sample mean - Conc|',np.abs(err).max())
    d=d[d.FDR<.05]
    diffs=d.mean_mut-d.mean_ctrl
    print('P12 raw normalized direction vs Fold',np.sum((np.sign(diffs)==np.sign(d.Fold))),len(d))
    rows=[]
    for sign,lbl in [(1,'gain'),(-1,'loss')]:
        s=d.loc[np.sign(d.Fold)==sign]
        allpairs=[]
        for i in range(1,5):
            for j in range(1,5):
                ok=(s[f'mut{i}']-s[f'ctrl{j}'])*sign>0
                rows.append((lbl,i,j,len(s),ok.sum(),ok.mean()))
                allpairs.append(ok)
        print('P12',lbl,'all 16 mutant-control comparisons agree',np.all(np.array(allpairs),axis=0).sum(),'of',len(s))
    tsv(pd.DataFrame(rows,columns=['direction','mut','ctrl','n','concordant','fraction']),'direction_P12_replicates.tsv')
    fs=[source,ABC/'reference/mm10_tss.bed', PEAKS/'P12/P12_K27ac_ctrl.bed',PEAKS/'Epi/K27ac_ctrl.bed']
    file_index(fs,'direction_validation_files.tsv')

def render():
    d=pd.read_csv(OUT/'direction_bins.tsv.gz',sep='\t')
    mpl.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,
                         'pdf.fonttype':42,'svg.fonttype':'none'})
    fig,ax=plt.subplots(figsize=(4.4,4.25))
    colors={'gain':'#ae3c2b','loss':'#30679c'}
    ax.axhline(0,c='#626d79',lw=.9,ls=':')
    for k,age in enumerate(AGES):
        for j,direction in enumerate(colors):
            val=d.loc[(d.timepoint==age)&(d.corrected_direction==direction),'PC1_ctrl']
            pos=2*k+j*.8
            art=ax.violinplot(val,[pos],widths=.76,showextrema=False)
            art['bodies'][0].set_facecolor(colors[direction])
            art['bodies'][0].set_alpha(.64)
            q=val.quantile([.25,.5,.75]).to_numpy()
            ax.plot([pos,pos],q[::2],lw=1.5,c='#142434',zorder=2)
            ax.scatter([pos],[q[1]],s=18,zorder=3,c='white',edgecolor='#142434')
            ax.text(pos,2.05,f'{len(val):,}',ha='center',va='bottom',fontsize=8.5,color=colors[direction])
    ax.set_xlim(-.56,3.36); ax.set_ylim(-1.63,2.29)
    ax.set_ylabel('Control PC1 at 25 kb  (positive = A)')
    ax.set_xticks([.4,2.4],['P12 / P13','Adult'])
    ax.tick_params(axis='x',length=0,pad=8)
    ax.legend([Line2D([],[],lw=7,c=colors[g],alpha=.75) for g in colors],
              ['Gain in mutant','Loss in mutant'],loc='lower center',bbox_to_anchor=(.5,1.005),
              ncol=2,frameon=False,handlelength=1)
    fig.suptitle('H3K27me3 changes by control compartment',fontsize=11,fontweight='bold',y=.98)
    fig.subplots_adjust(left=.17,bottom=.185,right=.99,top=.82)
    fig.text(.5,.055,'Counts are bins with ≥1 differential peak at FDR < 0.05.',ha='center',fontsize=8)
    fig.text(.5,.021,'Dots and bars show medians and interquartile ranges.',ha='center',fontsize=8)
    for ext in ['pdf','svg','png']:
        fig.savefig(FIG/f'panel_G_corrected.{ext}',dpi=300,bbox_inches='tight')
    plt.close(fig)

if __name__=='__main__':
    info()
    validate_pc1()
    early_counts()
    render()
