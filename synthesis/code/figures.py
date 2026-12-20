# synthesis/code/figures.py
"""Build the integrated Phase 2 figures from the archived comparisons."""
from pathlib import Path
import hashlib
import os
import sys

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle, FancyArrowPatch
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parents[1]
ROOT=HERE.parent
OUT=HERE/'figures'
SRC=HERE/'data'
UNIT=ROOT/'investigations/discordance/results'
LINK=ROOT/'investigations/gene_contacts/results'
GENE=ROOT/'reviews/synthesis_gene_check/results'
CHECK=ROOT/'reviews/synthesis_partner_check/results'
PATHS={}
INK='#132F46'
TEXT='#445F74'
GRID='#D3DFE5'
LINE='#7792A3'
BLUE='#155C95'
PINK='#903F73'
TEAL='#087962'
RUST='#BA5709'
PURPLE='#70469D'
SLATE='#556D80'
POOL=['F1','F2','M1','M2']
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':10.8,'text.color':INK,
                     'pdf.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'bap1-synthesis',
                     'axes.labelcolor':INK,'axes.edgecolor':LINE,'xtick.color':TEXT,'ytick.color':TEXT,
                     'axes.spines.left':False,'axes.spines.right':False,'axes.spines.top':False,
                     'xtick.major.size':0,'ytick.major.size':0,'xtick.major.pad':7,'ytick.major.pad':7})


def get(file):
    with file.open('rb') as f:
        PATHS[file.relative_to(ROOT).as_posix()]=hashlib.file_digest(f,'sha256').hexdigest()
    return pd.read_csv(file,sep='\t')


def table(data,name):
    out=SRC/(name+'.tsv')
    data.to_csv(out,sep='\t',index=False,na_rep='NA',float_format='%.12g')
    return data


def finished(fig,name):
    for suffix,meta in [('pdf',{'CreationDate':None,'ModDate':None}),('svg',{'Date':None}),('png',None)]:
        fig.savefig(OUT/f'{name}.{suffix}',facecolor='white',metadata=meta,dpi=192)
    fig.canvas.draw()
    r=fig.canvas.get_renderer()
    for tx in fig.findobj(mpl.text.Text):
        if not tx.get_visible() or not tx.get_text():continue
        a=tx.get_window_extent(r)
        if a.x0<-.5 or a.x1>fig.bbox.width+.5 or a.y0<-.5 or a.y1>fig.bbox.height+.5:
            raise ValueError(('Outside figure',name,tx.get_text(),a))
    plt.close(fig)
    print('wrote',name,flush=True)


def note(fig,x,y,msg,size=10.6,weight='normal',col=INK,**kwargs):
    fig.text(x,y,msg,fontsize=size,color=col,fontweight=weight,va='center',**kwargs)


def rule(fig,y,lo=.04,hi=.96):
    fig.add_artist(Line2D([lo,hi],[y,y],lw=.8,color=GRID,transform=fig.transFigure))


def canvas(title,sub,h=7.2):
    f=plt.figure(figsize=(12.5,h))
    note(f,.04,.948,title,18.7,'bold')
    note(f,.04,.897,sub,11.2,col=TEXT)
    rule(f,.859)
    return f


def yaxis(ax,lim,ticks,label=None):
    ax.set_ylim(*lim)
    ax.set_yticks(ticks)
    ax.set_axisbelow(True)
    ax.grid(axis='y',lw=.7,color=GRID)
    if lim[0]<0<lim[1]:
        ax.axhline(0,color=LINE,lw=1,zorder=1)
    if label:ax.set_ylabel(label,labelpad=9,fontsize=10.2)


def value(x,n=2):
    return f'{x:+.{n}f}'.replace('-','−')


def dot(ax,x,r,color,style='o',tiny=True,labels=True,top=True):
    v=r['effect']
    low,high=r['lo'],r['hi']
    ax.errorbar(x,v,yerr=np.array([[v-low],[high-v]]),color=color,capsize=4.2,lw=1.65,
                elinewidth=1.5,marker=style,ms=7,mec='white',mew=.8,zorder=4)
    if tiny:
        y=r[POOL].to_numpy('f8')
        np.testing.assert_allclose(y.mean(),v,atol=1.e-6)
        ax.scatter(x+np.array([-.097,-.051,.051,.097]),y,s=19,linewidth=1.05,
                   edgecolor=color,facecolor='white',zorder=3)
    if labels:
        tip=max(high,max(y) if tiny else v) if top else min(low,min(y) if tiny else v)
        ax.annotate(value(v),(x,tip),xytext=(0,5 if top else -5),textcoords='offset points',
                    va='bottom' if top else 'top',ha='center',color=color,weight='bold',fontsize=9.7,bbox=dict(fc='white',ec='none',pad=.5))


def shape():
    f=canvas('Similar H2AK119ub gains can accompany opposite DNA changes',
             'Adult Bap1 mutant minus control, in percentage points of total modified CG. The two panels use different sets of sites.')
    note(f,.045,.802,'A    Sites that normally gain modification',13.1,'bold')
    note(f,.045,.756,'Both groups gain about 0.75 log₂ units of H2AK119ub.',10.5,col=TEXT)
    note(f,.535,.802,'B    Sites active in adult controls',13.1,'bold')
    note(f,.535,.756,'Extra change associated with one large histone shift.',10.5,col=TEXT)
    z=get(UNIT/'effects.tsv.gz')
    z=z.rename(columns={'genome_lo':'lo','genome_hi':'hi'})
    a=z[(z['mask']=='windows')&z.spec.eq('raw_U')&z.model.eq('frozen')&z.outcome.eq('adult_T')]
    b=z[(z['mask']=='main')&z.spec.eq('group')&z.model.eq('control')&z.outcome.eq('adult_T')]
    regions=['core','mid','outer']
    xnames=['Center\n±250 bp','Flanks\n1–2 kb','Outer DNA\n3–12.5 kb']
    rows=[]
    for panel,data,pos,ylim,ticks,sets in [
        ('A',a,.09,[-11.7,11.7],[-10,-5,0,5,10],[('KR',PURPLE,'o'),('Ac',TEAL,'s')]),
        ('B',b,.579,[-3.35,6.55],[-2,0,2,4,6],[('U_vs_neither',BLUE,'o'),('A_vs_neither',TEAL,'s')])]:
        ax=f.add_axes([pos,.295,.367,.341])
        yaxis(ax,ylim,ticks,'Modified CG change (points)' if panel=='A' else 'Additional change (points)')
        ax.set_xticks(np.arange(3),xnames)
        ax.set_xlim(-.5,2.5)
        for j,(s,col,marker) in enumerate(sets):
            for i,zone in enumerate(regions):
                r=data[data.comparison.eq(s)&data.zone.eq(zone)]
                assert len(r)==1
                r=r.iloc[0]
                rows.append(r.to_dict()|{'panel':panel})
                dot(ax,i+[-.186,.186][j],r,col,style=marker,top=j>0)
        ax.tick_params(axis='x',labelsize=10.5)
    note(f,.06,.692,'●  H3K4me3 and RING1B rise',10.6,'bold',PURPLE)
    note(f,.315,.692,'■  H3K27ac falls',10.6,'bold',TEAL)
    note(f,.55,.692,'●  H2AK119ub rises',10.6,'bold',BLUE)
    note(f,.777,.692,'■  H3K27ac falls',10.6,'bold',TEAL)
    rule(f,.188)
    note(f,.04,.151,'A    Matched at both control ages. Across assignments, 761 and 2,733 distinct 500 bp windows meet the signal and coverage rules.',9.45,col=TEXT)
    note(f,.04,.109,'B    Among 13,221 eligible peaks, each contrast compares one large measured change with two small changes after balancing controls.',9.45,col=TEXT)
    note(f,.04,.067,'Open dots show the four sex-by-batch differences in pooled DNA. Bars show nominal 95% intervals from omitting chromosomes.',9.45,col=TEXT)
    table(pd.DataFrame(rows),'position')
    finished(f,'position')


def gene():
    f=canvas('5hmCG can rise where its share of modified CG falls',
             'Bap1 mutant minus control. Compare CpGs in full H2AK119ub gain peaks with other CpGs in the same gene.')
    note(f,.045,.805,'A    The 5hmCG difference grows with age',13.0,'bold')
    note(f,.045,.758,'5hmCG among all CGs, 2,351 genes',10.9,col=TEXT)
    note(f,.535,.805,'B    What contributes to the adult change?',13.0,'bold')
    note(f,.535,.758,'2,237 genes with measurable shares in both regions',10.6,col=TEXT)
    ax=f.add_axes([.10,.313,.343,.342])
    yaxis(ax,[-2.05,1.03],[-2,-1.5,-1,-.5,0,.5,1],'5hmCG change (points)')
    ax.set_xticks([0,1],['P12','Adult'])
    ax.set_xlim(-.57,1.57)
    note(f,.067,.693,'●  In gain peaks',10.5,'bold',PURPLE)
    note(f,.257,.693,'■  Rest of the gene',10.5,'bold',TEAL)
    z=get(GENE/'development.tsv')
    w=z[(z.test=='all')&(z.metric=='H')&z['where'].isin(['inside','rest'])&z.stage.isin(['P12','adult'])].rename(
        columns={'mean':'effect','ge_lo':'lo','ge_hi':'hi'})
    assert len(w)==4
    for i,r in w.iterrows():
        k=0 if r['where']=='inside' else 1
        dot(ax,(r.stage=='adult')+[-.182,.182][k],r,[PURPLE,TEAL][k],style=['o','s'][k],top=k==0)
    table(w,'gene_age')
    v=get(GENE/'geography.tsv')
    a=v[(v.test=='all')&(v.subset=='defined')&(v.arm.isin(['inside','rest']))&
        (v.metric.isin(['T','H','M','F','H_amount','H_composition']))].copy()
    assert len(a)==12
    table(a,'gene_components')
    note(f,.548,.693,'■  Amount term',10.3,'bold',BLUE)
    note(f,.767,.693,'■  5hmCG share term',10.3,'bold',PINK)
    bx=f.add_axes([.572,.313,.365,.342])
    yaxis(bx,[-2.05,1.34],[-2,-1.5,-1,-.5,0,.5,1],'Contribution (points)')
    bx.set_xticks([0,1],['In gain peaks','Rest of the gene'])
    bx.set_xlim(-.56,1.56)
    for x,arm in enumerate(['inside','rest']):
        sub=a[a.arm.eq(arm)].set_index('metric')
        terms=sub.loc[['H_amount','H_composition'],'mean']
        np.testing.assert_allclose(terms.sum(),sub.at['H','mean'],atol=1.e-8)
        for j,(v,c) in enumerate(zip(terms,[BLUE,PINK],strict=True)):
            u=x+[-.145,.145][j]
            bx.bar(u,v,width=.252,color=c,zorder=3)
            bx.annotate(value(v),(u,v),xytext=(0,4 if j==0 else -5),textcoords='offset points',ha='center',
                        va='bottom' if j==0 else 'top',weight='bold',color=c,fontsize=10.6)
        note(f,.669+.172*x,.218,'Net  '+value(sub.at['H','mean']),11,'bold',INK,ha='center')
    note(f,.273,.218,'Change in the gap    +1.71 points',10.8,'bold',INK,ha='center')
    rule(f,.17)
    note(f,.04,.134,'A    Each open dot compares two DNA pools by sex and batch or replicate label. Bars show 95% intervals from omitting chromosomes.',9.4,col=TEXT)
    note(f,.04,.095,'B    The two terms add to the change in 5hmCG before rounding. The share is 5hmCG / (5mCG + 5hmCG). It falls by 2.39 points in',9.4,col=TEXT)
    note(f,.065,.06,'peaks and 1.89 points elsewhere. This accounting cannot identify enzyme activity. Each pool contains DNA from three mice.',9.4,col=TEXT)
    finished(f,'gene_chemistry')


def contacts():
    f=canvas('Does the DNA response follow the gene or the contact?',
             'The adult Bap1 effect on 5hmCG share tracks gene membership even where control Hi-C favors the other gene.',h=7.8)
    # The cartoon gives symmetric distances without committing to one chosen locus.
    ax=f.add_axes([.035,.698,.508,.127])
    ax.set_xlim(0,1)
    ax.set_ylim(0,1)
    ax.axis('off')
    points=[.165,.5,.835]
    ax.plot([.02,.98],[.46,.46],color=GRID,lw=4,solid_capstyle='butt')
    ax.plot([.02,.635],[.46,.46],color=TEAL,lw=5,solid_capstyle='butt')
    ax.plot([.74,.98],[.46,.46],color=RUST,lw=5,solid_capstyle='butt')
    for x,c,s in zip(points,[TEAL,INK,RUST],['Same gene','Focal bin','Other gene'],strict=True):
        ax.add_patch(Rectangle((x-.021,.31),.042,.30,facecolor=c,edgecolor='white',lw=1,zorder=4))
        ax.text(x,.135,s,ha='center',va='center',fontsize=10.4,fontweight='bold',color=c)
    for x,h in zip(points,points[1:]):
        ax.add_patch(FancyArrowPatch((x,.85),(h,.85),arrowstyle='<->',mutation_scale=11,lw=1,color=TEXT))
    ax.text(.5,.85,' equal distance ',bbox=dict(fc='white',ec='none',pad=1.3),fontsize=9.8,color=TEXT,ha='center',va='center')
    note(f,.577,.79,'Compare adult DNA responses at 5 kb intervals.',10.6,'bold')
    note(f,.577,.747,'A positive difference means that the focal response',10.1,col=TEXT)
    note(f,.577,.715,'tracks its own gene more closely. Zero means a tie.',10.1,col=TEXT)
    rule(f,.674)
    note(f,.045,.627,'A    The same-gene advantage varies with contact preference',11.7,'bold')
    note(f,.69,.627,'B    The same 237 focal genes',11.7,'bold')
    note(f,.045,.582,'311,244 comparisons in 3,394 focal genes, grouped by P13 control Hi-C.',9.9,col=TEXT)
    note(f,.69,.582,'Both choices at the same separation.',9.9,col=TEXT)
    left=f.add_axes([.103,.265,.496,.272])
    right=f.add_axes([.707,.265,.245,.272])
    for a in [left,right]:
        yaxis(a,[-.21,.60],[-.2,0,.2,.4,.6])
    left.set_ylabel('Rank correlation difference\nsame gene − other gene',fontsize=10.1)
    left.set_xlim(-.48,5.48)
    left.axvline(2.5,ls='--',lw=1,color=LINE,zorder=0)
    data=get(LINK/'repeat_grid.tsv')
    m=data[data.stat.eq('rho_gap')&data.target.isin(['F','T'])&data.group.str.startswith('range')].copy()
    assert len(m)==12
    seg=get(CHECK/'exact.tsv')
    b=seg[seg.selection.eq('strong')&seg.matching.eq('lag')&seg.target.isin(['F','T'])&seg.favored.isin(['same','other'])]
    assert len(b)==4
    table(m,'contact_ranges')
    table(b,'contact_matched')
    for i,key in enumerate(['F','T']):
        s=m[m.target.eq(key)].sort_values('group')
        x=np.arange(6)+[-.065,.065][i]
        style,col=[('o',PINK),('s',BLUE)][i]
        left.errorbar(x,s.value,yerr=[s.value-s.lo,s.hi-s.value],color=col,linestyle='none',
                      marker=style,ms=7.6,mec='white',mew=.9,lw=1.6,capsize=3.5,zorder=4)
        a=b[b.target.eq(key)].set_index('favored').loc[['other','same']]
        right.errorbar(np.array([0,1])+[-.118,.118][i],a.estimate,
                       yerr=[a.estimate-a.lower,a.upper-a.estimate],color=col,ls='none',
                       marker=style,ms=7.6,mec='white',mew=.9,lw=1.6,capsize=3.5,zorder=4)
    labels=['≥2×','1.5–2×','1–1.5×','1–1.5×','1.5–2×','≥2×']
    left.set_xticks(range(6),[f'{l}\n{n:,}' for l,n in zip(labels,s.genes,strict=True)],fontsize=9.4)
    note(f,.05,.225,'Genes',9.3,col=TEXT)
    note(f,.227,.154,'Other gene favored',10.5,'bold',RUST,ha='center')
    note(f,.473,.154,'Same gene favored',10.5,'bold',TEAL,ha='center')
    right.set_xlim(-.55,1.55)
    right.set_xticks([0,1],['Other gene','Same gene'],fontsize=10)
    note(f,.83,.177,'Favored by >1.5×',10,col=TEXT,ha='center')
    rule(f,.126)
    note(f,.04,.086,'●  5hmCG share',10.5,'bold',PINK)
    note(f,.222,.086,'■  Total modified CG',10.5,'bold',BLUE)
    note(f,.433,.086,'Bars show 95% intervals from omitting whole chromosomes.',9.8,col=TEXT)
    note(f,.04,.043,'Each DNA batch supplies two pools per genotype. I exchanged the focal and partner batches and averaged. Genes can enter several groups.',9.35,col=TEXT)
    finished(f,'contact_choice')


def partition():
    f=canvas('A gene average captures more of the change in 5hmCG share',
             'Adult Bap1 mutant minus control. The comparison uses the same 5 kb intervals for all four DNA measurements.')
    z=get(LINK/'anatomy.tsv')
    a=z[(z['sample']=='six')&z.weight.eq('gene')&z.stat.eq('share_between')&
        z.mark.isin(['F','T','M','H'])].set_index('mark').loc[['F','H','M','T']]
    assert a.bins.eq(63547).all() and a.genes.eq(3020).all()
    table(a.reset_index(),'between_genes')
    note(f,.045,.803,'A    Where do the changes recur?',13,'bold')
    note(f,.045,.754,'63,547 intervals across 3,020 genes, equally weighted by gene',9.8,col=TEXT)
    note(f,.541,.803,'B    Compare regions within the same gene',13,'bold')
    note(f,.541,.754,'Normal P20 H3K27ac, top vs bottom fifth in each of 2,922 genes',9.8,col=TEXT)
    left=f.add_axes([.147,.303,.308,.352])
    left.set_xlim(0,100)
    left.set_xticks([0,25,50,75,100],['0%','25%','50%','75%','100%'])
    left.set_ylim(-.5,3.5)
    left.set_yticks([3,2,1,0],['5hmCG share','5hmCG','5mCG','Modified CG'],fontsize=10.7)
    for j,(k,r) in enumerate(a.iterrows()):
        mass=r['mean']*100
        y=3-j
        left.barh(y,mass,height=.535,color=INK)
        left.barh(y,100-mass,left=mass,height=.535,color='#C9DFE8')
        left.plot([r.lo*100,r.hi*100],[y+.313]*2,lw=1.4,color=SLATE)
        left.text(mass*.5,y,f'{mass:.0f}%',weight='bold',color='white',va='center',ha='center')
        left.text((mass+100)/2,y,f'{100-mass:.0f}%',weight='bold',color=INK,va='center',ha='center')
    note(f,.127,.703,'■  Between genes',10.3,'bold',INK)
    f.add_artist(Rectangle((.311,.695),.011,.017,facecolor='#C9DFE8',transform=f.transFigure))
    note(f,.328,.703,'Within genes',10.3,'bold',INK)
    v=get(LINK/'local_effects.tsv')
    b=v[(v.scope=='all')&(v.selection=='ac20')&(v.match=='unrestricted')&v.feature.isin(['F','T','M','H'])&v.side.isin(['high','low'])]
    assert len(b)==8
    table(b,'activity_extremes')
    right=f.add_axes([.575,.303,.374,.352])
    yaxis(right,[-2.95,2.97],[-2,-1,0,1,2],'Change (points)')
    right.set_xticks(np.arange(4),['5hmCG\nshare','5hmCG','5mCG','Modified\nCG'],fontsize=10.4)
    right.set_xlim(-.54,3.54)
    for j,feat in enumerate(['F','H','M','T']):
        for off,arm,clr,marker in [(-.18,'low',SLATE,'o'),(.18,'high',TEAL,'s')]:
            r=b[b.side.eq(arm)&b.feature.eq(feat)].iloc[0].rename({'estimate':'effect'})
            dot(right,j+off,r,clr,style=marker,top=r.effect>0)
    note(f,.571,.703,'●  Lower H3K27ac',10.3,'bold',SLATE)
    note(f,.764,.703,'■  Higher H3K27ac',10.3,'bold',TEAL)
    note(f,.041,.172,'A    The bars partition covariance between two DNA batches at 5 kb. The dark segment gives the part carried by gene means.',9.65,col=TEXT)
    note(f,.041,.126,'B    Another study’s granule-cell ChIP defines high and low regions. These regions differ in starting DNA modification.',9.65,col=TEXT)
    note(f,.065,.088,'Open dots show the four pool contrasts. Horizontal marks in A and vertical bars in B show 95% chromosome intervals.',9.65,col=TEXT)
    note(f,.065,.048,'The location of the changes is reproducible. The comparison cannot tell which chromatin feature caused them.',9.65,col=TEXT)
    finished(f,'gene_scale')


if __name__=='__main__':
    OUT.mkdir(exist_ok=True)
    SRC.mkdir(exist_ok=True)
    for make in [gene,contacts,partition,shape]:
        make()
    (SRC/'figure_sources.sha256').write_text(''.join(f'{h}  {f}\n' for f,h in sorted(PATHS.items())))
    print('Sources',len(PATHS))
