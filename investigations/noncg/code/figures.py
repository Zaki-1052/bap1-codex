# investigations/noncg/code/figures.py
"""Generate vector reports and compact previews from the retained tables."""
from pathlib import Path
import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter

DEST=Path(os.environ['DEST'])
OUT=DEST/'results'
FIG=DEST/'figures'
FIG.mkdir(exist_ok=True)
INK='#102b3a'; MUTE='#476173'; PALE='#dfe7ec'; CTRL='#2e607e'; MUT='#b64138'; TEAL='#00766d'; GOLD='#986600'; GRAY='#8094a0'; MAG='#754778'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':9.4,'axes.labelsize':10.3,
    'axes.labelcolor':INK,'axes.titlecolor':INK,'axes.spines.top':False,'axes.spines.right':False,
    'axes.edgecolor':'#a7b9c4','axes.linewidth':.7,'xtick.color':MUTE,'ytick.color':MUTE,
    'xtick.labelsize':9.1,'ytick.labelsize':9.1,'legend.fontsize':8.8,'legend.frameon':False,
    'figure.facecolor':'white','pdf.fonttype':42,'svg.fonttype':'none','text.color':INK})
def read(name):return pd.read_csv(OUT/name,sep='\t',dtype={'batch':str})
def base(title,note):
    f,a=plt.subplots(2,2,figsize=(12.8,9.0))
    f.subplots_adjust(left=.118,right=.977,top=.81,bottom=.12,hspace=.72,wspace=.56)
    f.text(.047,.947,title,fontsize=17.6,fontweight='bold',va='top')
    f.text(.047,.896,note,fontsize=10.3,color=MUTE,va='top')
    for ax in a.flat:
        ax.set_axisbelow(True)
        ax.tick_params(length=3)
    return f,a.flat
def panel(ax,letter,title,sub,grid='y'):
    ax.text(0,1.163,letter+'    '+title,fontsize=11.4,fontweight='bold',transform=ax.transAxes,ha='left',va='baseline')
    ax.text(0,1.064,sub,fontsize=8.8,transform=ax.transAxes,color=MUTE,va='baseline')
    ax.grid(axis=grid,color=PALE,linewidth=.65)
def save(f,key,foot):
    f.text(.047,.036,foot,fontsize=8.7,color=MUTE,va='center')
    f.savefig(FIG/(key+'.pdf'))
    f.savefig(FIG/(key+'.png'),dpi=200)
    f.savefig(Path(os.environ['TMPDIR'])/(key+'.png'),dpi=105)
    plt.close(f)
    print(key,flush=True)
def pointplot(ax,tab,labels,colors,lim=None,col='diff_log2ratio'):
    ax.axvline(0,color=INK,lw=.8,alpha=.72)
    for j,r in enumerate(tab):
        center=r[col]
        ax.errorbar(center,j,xerr=np.array([[center-r.ci95_low],[r.ci95_high-center]]),color=colors[j],fmt='o',ms=6,capsize=3,lw=1.8)
    ax.set_yticks(range(len(tab)),labels)
    ax.set_ylim(len(tab)-.5,-.5)
    if lim:ax.set_xlim(*lim)
    ax.spines['left'].set_visible(False)
    ax.tick_params(axis='y',length=0)
def dots(ax,d,var,levels,lab):
    for j,k in enumerate(levels):
        for i,(cond,color) in enumerate([('ctrl',CTRL),('mut',MUT)]):
            h=d[(d[var]==k)&(d.condition==cond)].sort_values(['batch','replicate'])
            y=h.log2ratio.to_numpy()
            n=len(y)
            assert n>0
            xx=j+[-.15,.15][i]
            # Distinct symbols for the two principal adult preparations.
            off=np.linspace(-.075,.075,n)
            for u,z,b in zip(xx+off,y,h.batch):
                ax.scatter(u,z,color=color,s=37,marker='D' if str(b)=='250724' else 'o',edgecolor='white',lw=.7,zorder=4)
            ax.plot([xx-.115,xx+.115],[y.mean()]*2,color=color,lw=2.3,zorder=3)
    ax.axhline(0,color=INK,lw=.75)
    ax.set_xticks(range(len(levels)),lab)
    ax.set_xlim(-.5,len(levels)-.5)
    cb=[Line2D([0],[0],lw=0,marker='o',color=x,label=l) for x,l in [(CTRL,'Control'),(MUT,'Mutant')]]
    return cb

def overview():
    f,a=base('Modified CAC changes track the adult MeCP2-GST signal',
        'Cerebellum after Bap1 deletion. Positive differences indicate higher mutant signal. The two pilot chemistries share four mice.')
    ax=a[0];panel(ax,'A','Change across individual GST windows','Group EM-seq tracks. Shared CAC sites outside Cre regions.')
    d=pd.read_parquet(OUT/'GST401_inputs.parquet')
    curve=[]
    for group,key,color in [('down','GST loss',MUT),('invariant','Below threshold',GRAY),('up','GST gain',TEAL)]:
        x=np.sort(d.loc[d.group==group,'CAC_delta'].dropna().to_numpy())
        r=np.arange(1,len(x)+1)/len(x)
        ax.plot(x,r,lw=2.1,color=color,label=f'{key}   {len(x):,}')
    ax.axvline(0,color=INK,lw=.8)
    ax.set_ylim(-.01,1.02);ax.set_xlim(-19,36)
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    ax.set_xlabel('Change at modified CACs (percentage points)')
    ax.set_ylabel('Cumulative share of windows')
    ax.legend(loc='lower right',handlelength=1.55,facecolor='white',frameon=True,edgecolor='none',framealpha=.9)
    ax=a[1];panel(ax,'B','Same positions in the pilot mice','Each point compares one mutant with one control at shared CACs')
    x=read('pilot_pair_summary.tsv.gz').query("feature=='GST401' and aggregation=='matched_pair' and context=='CAC'")
    pairs=['m3201_c3139','m3391_c3139','m3201_c3200','m3391_c3200']
    for m,method,color,label in [(0,'emseq',TEAL,'EM-seq'),(1,'wgbs',MAG,'WGBS')]:
        for j,(g,sub) in enumerate([('down','clean'),('invariant','clean'),('up','clean'),('up','sec56_CGnotincr'),('up','CpGabsent')]):
            r=x[(x.method==method)&(x.group==g)&(x.subset==sub)].iloc[0]
            vals=r[pairs].to_numpy(float);xx=j+[-.125,.125][m]
            ax.scatter(xx+np.linspace(-.055,.055,4),vals,s=31,color=color,label=label if j==0 else None,alpha=.83,edgecolor='white',lw=.45)
            ax.plot([xx-.105,xx+.105],[r.delta_pp]*2,lw=2.2,color=color)
    ax.set_xticks(range(5),['Loss','Below\nthreshold','Gain','Gain, no\n5mCG rise','Gain, no\nCG motif'])
    ax.axhline(0,color=INK,lw=.8)
    ax.set_ylabel('Modified CAC change (pp)');ax.set_ylim(-11,22)
    ax.legend(loc='upper left')
    ax=a[2];panel(ax,'C','Predicting GST fold change','Held-out chromosomes. Sites below threshold are refit separately.',grid='x')
    m=read('GST401_sensitivity.tsv').query("outcome=='Fold'")
    models=['old','new','new_CAC','new_CH']
    for j,(label,col,name) in enumerate([('clean',CTRL,'All eligible (196,641)'),('below_threshold',GOLD,'Below threshold (187,997)')]):
        v=m[m.subgroup==label].set_index('model').loc[models,'R2']
        y=np.arange(4)+[-.17,.17][j]
        ax.barh(y,v,height=.31,color=col,label=name)
        for l,val in zip(y,v):ax.text(val+.011,l,f'{val:.3f}',va='center',fontsize=8.4)
    ax.set_yticks(range(4),['Lab CG + marks','Updated model','Add CAC change','Add CH changes'])
    ax.set_ylim(3.6,-.65);ax.set_xlim(0,.7);ax.set_xlabel('Held-out R²')
    ax.legend(loc='upper right',fontsize=8.4,handlelength=1.2)
    ax=a[3];panel(ax,'D','GST by developmental stage','10 kb tiles ranked by CAC change, independent of GST')
    d=read('GST_library_ratios.tsv').query("selector=='emseq' and context=='CAC' and population=='all' and role=='primary'")
    cb=dots(ax,d,'stage',['P12','P13','adult'],['P12\n2 per group','P13\n5 per group','Adult\n7 per group'])
    ax.set_ylabel('GST log₂(high / low decile)');ax.legend(handles=cb,loc='upper left')
    ax.set_ylim(-.42,.84)
    save(f,'readout','pp = percentage points. GST denotes recombinant MeCP2-GST CUT&RUN. Horizontal ticks show means. Diamonds mark the first adult preparation.')
def motif():
    f,a=base('GST redistribution favors CAC-rich sequence within the same 10 kb region',
       'Pairs of 200 bp segments have equal CpG and CAC + CTC counts and differ in GC content by at most 2 percentage points.')
    ax=a[0];panel(ax,'A','A local comparison in adult libraries','Regional CA changes exclude CAC. One pair per 10 kb tile.')
    d=read('motif_matched_libraries.tsv.gz').query("selector=='emseq_CAother' and subset=='main' and mark=='gst' and stage=='adult' and role=='primary'")
    for cond,offset,color in [('ctrl',-.15,CTRL),('mut',.15,MUT)]:
        by=d[d.condition.eq(cond)].sort_values(['batch','replicate'])
        order=by.track.unique()
        for shift,name in zip(np.linspace(-.075,.075,len(order)),order):
            z=by[by.track.eq(name)].set_index('level').loc[['low','high']]
            ax.plot(np.array([0,1])+offset+shift,z.log2ratio,color=color,lw=.85,alpha=.29)
    cb=dots(ax,d,'level',['low','high'],['Low CA change\n15,802 pairs','High CA change\n16,119 pairs'])
    ax.set_ylabel('GST log₂(CAC-rich / CTC-rich)')
    ax.legend(handles=cb,loc='lower left',ncol=2)
    ax.set_ylim(-.09,.395)
    ax=a[1];panel(ax,'B','Specificity across assays','High versus low CA change, library-based 95% intervals',grid='x')
    d=read('motif_matched_contrasts.tsv').query("level=='difference' and batch=='primary'")
    s=d.query("selector=='emseq_CAother' and subset=='main'").set_index(['stage','mark'])
    rows=[s.loc[k] for k in [('P12','gst'),('P13','gst'),('adult','gst'),('adult','ub'),('adult','ac'),('adult','atac')]]
    pointplot(ax,rows,['P12 GST','P13 GST','Adult GST','Adult H2AK119ub','Adult H3K27ac','Adult ATAC'],[GRAY,GRAY,TEAL,CTRL,CTRL,CTRL],(-.15,.20))
    ax.set_xlabel('Mutant − control (log₂ ratio contrast)')
    ax=a[2];panel(ax,'C','Selection and sequence checks','Adult GST. Each row uses the stated subset of matched pairs.',grid='x')
    s=d.query("stage=='adult' and mark=='gst'").set_index(['selector','subset'])
    rows=[s.loc[('emseq_CAother',k)] for k in ['main','exactGC','noCG','noRepeat','noGST_peak']]+[s.loc[('wgbs_CAother','main')]]
    pointplot(ax,rows,['All pairs','Exact GC match','No local CG','No repeats','No GST peak','WGBS selector'],[TEAL]+[CTRL]*4+[MAG],(-.015,.31))
    ax.set_xlabel('Mutant − control (log₂ ratio contrast)')
    ax=a[3];panel(ax,'D','Direct counts of paired fragments','Start-coordinate MAPQ ≥ 30, exact endpoint duplicates collapsed',grid='x')
    s=read('fragment_contrasts.tsv').query("assay=='motif' and group=='high_minus_low' and subset=='main' and counting=='map30_unique' and stage=='adult' and batch=='primary'").set_index('span')
    rows=[s.loc[k] for k in ['all','[1,100)','[100,180)','[180,501)']]
    pointplot(ax,rows,['All lengths','<100 bp','100–179 bp','180–500 bp'],[TEAL,CTRL,CTRL,CTRL])
    ax.set_xlabel('Mutant − control (log₂ ratio contrast)')
    save(f,'motif','Points in panel A are individual libraries. Other panels give the genotype effect on the difference between high- and low-change regions. See Methods for subsets.')
def spatial():
    f,a=base('At closing ATAC sites, the largest GST increase lies outside the center',
        '3,782 adult ATAC sites. The center spans 401 bp. Flanks span 501–2,000 bp on both sides.')
    ax=a[0];panel(ax,'A','Change in DNA modification','Peak means from evoC and EM-seq. One center lacks CAC calls.')
    d=read('spatial_GST_libraries.tsv').query("assay=='atac' and group=='loss' and subset=='all'")
    ca=read('combined_contrasts.tsv').query("assay=='ATAC' and group=='loss' and context=='CAC'").set_index('subset')
    for j,(zone,color,label) in enumerate([('core',MAG,'Center'),('flank',TEAL,'Flanks')]):
        v=[d[zone+'_mc'].iloc[0],d[zone+'_hmc'].iloc[0],ca.at[zone,'delta_locus']]
        xx=np.arange(3)+[-.17,.17][j];ax.bar(xx,v,width=.32,color=color,label=label)
        for pos,val in zip(xx,v):ax.text(pos,val+(.25 if val>=0 else -.35),f'{val:+.2f}',ha='center',va='bottom' if val>=0 else 'top',fontsize=8.9)
    ax.axhline(0,color=INK,lw=.8);ax.set_ylim(-3.7,8.6)
    ax.set_xticks(range(3),['5mCG','5hmCG','Modified CAC']);ax.set_ylabel('Mutant − control (pp)')
    ax.legend(loc='upper right',handlelength=1.2)
    ax=a[1];panel(ax,'B','GST signal per library','Within-library ratios remove sample-wide multiplicative scaling')
    u=d[d.role=='primary'].copy();u['replicate']=u.track.str.split('_').str[-1].astype(int);u['log2ratio']=np.log2(u.core/u.flank)
    cb=dots(ax,u,'stage',['P12','P13','adult'],['P12\n2 per group','P13\n5 per group','Adult\n7 per group'])
    ax.set_ylabel('GST log₂(center / flank)');ax.set_ylim(-.12,1.83);ax.legend(handles=cb,loc='upper right',ncol=2)
    ax=a[2];panel(ax,'C','Testing nonlinear response models','Trained on other ATAC peaks, tested on held-out chromosomes',grid='x')
    r=read('calibration_relative.tsv').query("training=='other'").set_index('model')
    m=['monotone','two_densities','chemistry','chem_ATAC','chem_all']
    vs=r.loc[m,'predicted'].to_numpy()
    ax.barh(range(len(vs)),vs,color=[GRAY,GRAY,CTRL,TEAL,CTRL],height=.58)
    ax.axvline(r.observed.iloc[0],ls='--',color=MUT,lw=1.8,label='Observed')
    for i,v in enumerate(vs):ax.text(v+.012,i,f'{v:.3f}',ha='left',va='center',color='white',fontsize=8.5,fontweight='bold')
    ax.set_ylim(4.6,-.7);ax.set_xlim(-.71,0)
    ax.set_yticks(range(5),['Monotone','Two densities','DNA + region','Add ATAC','Add ATAC + marks'])
    ax.set_xlabel('Change in GST log₂(center / flank)')
    ax.text(-.6,0,'Observed',color=MUT,va='center',fontsize=8.8)
    ax=a[3];panel(ax,'D','Balancing closing and other ATAC sites','GST shift versus other sites. Weights change the population.',grid='x')
    b=read('calibration_matched.tsv').query("subset=='difference'").set_index('model')
    rows=[b.loc[k] for k in ['all','two_sq','chemical','plus_baseline','plus_ATAC']]
    pointplot(ax,rows,['Unweighted','Two densities','More DNA terms','Add WT marks','Add ATAC change'],[MUT,CTRL,CTRL,CTRL,TEAL],(-.54,.08))
    ax.set_xlabel('Closing − other (change in log₂ ratio)')
    save(f,'spatial','pp = percentage points. Panel B shows the two primary adult preparations. Panel C compares ratios of mean signals. Panel D uses library-level ratios and 95% intervals.')
if __name__=='__main__':
    overview()
    motif()
    spatial()
