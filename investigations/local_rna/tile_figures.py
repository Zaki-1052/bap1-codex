# investigations/local_rna/tile_figures.py
"""Figures for the fixed-grid RNA comparisons and selected local examples."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from common import read
from tile_summary import RES

HERE=Path(__file__).resolve().parent
FIG=HERE/'figures'
CONTROL='#aa6c37'
MUTANT='#24556d'
GAIN='#24556d'
LOSS='#ae6841'
FLAGS=['both','k4_alone','ring_alone','neither','ac_loss']
LABELS=['Both ↑','H3K4me3 ↑ alone','RING1B ↑ alone','Neither ↑','H3K27ac ↓']


def main_figure():
    q=read(RES/'tile_effects.tsv.gz',dtype={'split':str})
    d=q[q['split'].eq('11')&q.subset.eq('distal_outside_ring')&q.normalization.eq('size_factor')&q.unit.eq('tile')]
    libs=read(RES/'tile_libraries.tsv.gz',dtype={'split':str})
    libs=libs[libs['split'].eq('11')&libs.subset.eq('distal_outside_ring')]
    meta=read(RES/'sample_normalization.tsv').set_index('public_name')
    det=read(RES/'tile_detection.tsv.gz',dtype={'split':str})
    con=read(RES/'tile_DNA_by_RNA.tsv.gz',dtype={'split':str})
    con=con[con['split'].eq('11')&con.direction.eq('gain')&con.flag.eq('both')&
            con.selection.eq('zero_both')&con.weighting.eq('tile')]
    fig,ax=plt.subplots(2,2,figsize=(11.4,8),layout='constrained')
    a=ax[0,0]
    for i,flag in enumerate(FLAGS):
        for kind,yoff,color in [('gain',-.14,GAIN),('loss',.14,LOSS)]:
            z=d[d.direction.eq(kind)&d.flag.eq(flag)&d.metric.eq('frag_logmean')].iloc[0]
            lib=libs[libs.direction.eq(kind)&libs.flag.eq(flag)&libs.metric.eq('frag_logmean')].set_index('sample').loc[meta.index]
            pair=lib.value.to_numpy()[1::2]-lib.value.to_numpy()[::2]
            a.scatter(pair,np.full(len(pair),i+yoff),s=12,facecolors='none',edgecolors=color,alpha=.4,lw=.65)
            a.errorbar(z.effect,i+yoff,xerr=[[z.effect-z.lo],[z.hi-z.effect]],fmt='o',
                       color=color,capsize=3,ms=5,lw=1.6)
    a.set_yticks(range(len(FLAGS)),LABELS)
    a.invert_yaxis();a.axvline(0,c='.5',lw=.7);a.axhline(3.5,c='.65',lw=.6,ls='--')
    a.set_title('A  Central 500 bp RNA')
    a.set_xlabel('Log₂ mutant / control, matched library pairs')
    a.legend(handles=[Line2D([0],[0],c=c,marker='o',label=l) for c,l in [(GAIN,'Normal DNA gain'),(LOSS,'Normal DNA loss')]],fontsize=8,loc='lower right')
    a.grid(axis='x',alpha=.2)
    a=ax[0,1]
    b=read(RES/'tile_balanced_effects.tsv.gz',dtype={'split':str})
    z=b[b['split'].eq('11')&b.subset.eq('distal_outside_ring')&b['contrast'].eq('both_minus_neither')&
        b.design.eq('add_control_RNA')&b.group.eq('both_minus_neither')]
    for i,(metric,label) in enumerate([('frag_logmean','Central 500 bp'),('focal_log','Core/flank base ratio'),('outward_log','Outward/inward base ratio')]):
        for kind,yoff,color in [('gain',-.14,GAIN),('loss',.14,LOSS)]:
            row=z[z.direction.eq(kind)&z.metric.eq(metric)].iloc[0]
            a.errorbar(row.effect,i+yoff,xerr=[[row.effect-row.lo],[row.hi-row.effect]],fmt='o',c=color,ms=5,capsize=3)
    a.set_yticks(range(3),['Central 500 bp','Core/flank base ratio','Outward/inward base ratio'])
    a.invert_yaxis();a.axvline(0,c='.5',lw=.7);a.grid(axis='x',alpha=.2)
    a.set_xlabel('Additional log₂ effect at both ↑')
    a.set_title('B  Both ↑ vs neither, weighted')
    a=ax[1,0]
    for i,(key,title) in enumerate([('distal_outside_ring','Distal outside RING1B'),('distal_outside_ring_intergenic_2kb','No gene ±2 kb')]):
        z=det[det['split'].eq('11')&det.direction.eq('gain')&det.flag.eq('both')&det.subset.eq(key)].iloc[0]
        for j,cond in enumerate(['ctrl','mut']):
            y=2*i+j
            n=z.n;x=z[f'n_{cond}_frag_any'];dense=z[f'n_{cond}_frag_5in3'];left=0
            for k,c in zip([n-x,x-dense,dense],['#d0d6d9','#a3c0cd','#24556d']):
                a.barh(y,k/n,left=left,height=.76,color=c)
                if k:
                    a.text(left+k/n/2,y,str(int(k)),ha='center',va='center',
                           color='white' if c=='#24556d' else '#1c3038',fontsize=8.8)
                left+=k/n
    a.set_yticks(range(4),['Distal C','Distal M','No gene ±2 kb C','No gene ±2 kb M'])
    a.invert_yaxis();a.set_xlim(0,1)
    a.set_xlabel('Fraction of 500 bp tiles')
    a.set_title('C  Both ↑ during normal DNA gain')
    a.legend(handles=[Patch(color=c,label=l) for c,l in zip(['#d0d6d9','#a3c0cd','#24556d'],
            ['Zero','Detected, sparse','≥5 in ≥3 libraries'])],fontsize=8,loc='lower center',bbox_to_anchor=(.5,-.26),ncol=3)
    a=ax[1,1]
    for i,key in enumerate(['distal_outside_ring','distal_outside_ring_intergenic_2kb']):
        z=con[con.subset.eq(key)].set_index('metric')
        for j,(metric,label,color) in enumerate([('mean_DNA_selected','Zero core RNA','#7d909b'),
                                                  ('mean_DNA_others','Any core RNA','#24556d')]):
            qq=z.loc[metric];yy=i+(.14 if j else -.14)
            a.errorbar(qq.effect,yy,xerr=[[qq.effect-qq.lo],[qq.hi-qq.effect]],fmt='o',c=color,ms=5,capsize=3)
        frac=z.loc['signed_fraction','effect']*100
        nzero=int(z.loc['signed_fraction','n_selected']);n=int(z.loc['signed_fraction','n'])
        a.text(.98,i+.02,f'{nzero}/{n} zero\n{frac:.1f}% net deficit',transform=a.get_yaxis_transform(),ha='right',va='center',fontsize=8.3)
    a.set_yticks([0,1],['Distal outside RING1B','No gene ±2 kb'])
    a.invert_yaxis();a.axvline(0,c='.5',lw=.7);a.grid(axis='x',alpha=.2)
    a.set_xlabel('Adult mutant − control total modified CG (pp)')
    a.set_xlim(-12.1,1.0)
    a.set_title('D  DNA deficits at RNA-undetected sites')
    a.legend(handles=[Line2D([0],[0],c=c,marker='o',label=l) for c,l in [('#7d909b','Zero core RNA'),('#24556d','Any core RNA')]],fontsize=8,loc='lower center',bbox_to_anchor=(.5,-.24),ncol=2)
    fig.suptitle('Distal 500 bp tiles outside tested RING1B peaks',fontsize=14)
    fig.savefig(FIG/'tile_rna.pdf')
    fig.savefig(FIG/'tile_rna.png',dpi=180)
    plt.close(fig)


def case_figure():
    x=read(RES/'tile_cases.tsv.gz').set_index('site_id')
    z=read(RES/'tile_case_profiles.tsv.gz')
    anno=read(RES/'tile_case_annotation_M25.tsv.gz')
    fig,axes=plt.subplots(2,2,figsize=(10.9,7.5),layout='constrained')
    rows=[('w30673','A  Csmd2, annotated exon'),('w96430','B  Foxn3, intronic'),
          ('w15599','C  Intergenic, H3K4me3 ↑ alone'),('w27403','D  Astn2, antisense candidate')]
    for ax,(site,title) in zip(axes.flat,rows):
        c=x.loc[site]
        s=z[z.site_id.eq(site)&z.start.ge(-2500)&z.end.le(2500)].copy()
        for (strand,condition),d in s.groupby(['strand','condition']):
            y=d.groupby('start').scaled_depth.mean()
            sign=1 if strand=='+' else -1
            for name,k in d.groupby('sample'):
                ax.plot((k.start+125)/1000,sign*k.scaled_depth,color=CONTROL if condition=='ctrl' else MUTANT,alpha=.12,lw=.65)
            ax.plot((y.index+125)/1000,sign*y,color=CONTROL if condition=='ctrl' else MUTANT,
                    ls='--' if condition=='ctrl' else '-',lw=1.8,label=condition if strand=='+' else None)
        ax.axhline(0,c='.5',lw=.7);ax.axvspan(-.25,.25,color='#d9dce0',alpha=.55)
        for a in anno[(anno.chrom==c.chrom)&anno.kind.eq('exon')&anno.start.lt(c.center+2500)&anno.end.gt(c.center-2500)].itertuples():
            ax.axvspan(max((a.start-c.center)/1000,-2.5),min((a.end-c.center)/1000,2.5),color='#7b8f9b',alpha=.1)
        ax.set_xlim(-2.5,2.5)
        ax.set_title(title)
        ax.set_xlabel(f'{c.chrom}:{c.start:,}–{c.end:,}, distance from center (kb)')
        ax.set_ylabel('Aligned bases / bp / scaled library\n(+ above, − below)')
        ax.text(.02,.96,f'Core C→M {int(c.ctrl_frag_raw)}→{int(c.mut_frag_raw)}\nAdult ΔDNA {c.total_adult11:+.1f} pp',
                transform=ax.transAxes,ha='left',va='top',fontsize=8,
                bbox={'facecolor':'white','edgecolor':'none','alpha':.78})
    axes[0,0].legend(handles=[Line2D([0],[0],c=c,ls=l,label=t) for c,l,t in
         [(CONTROL,'--','Control'),(MUTANT,'-','Mutant')]],fontsize=8,loc='upper right')
    fig.savefig(FIG/'tile_cases.pdf')
    fig.savefig(FIG/'tile_cases.png',dpi=180)
    plt.close(fig)


if __name__=='__main__':
    main_figure()
    case_figure()
