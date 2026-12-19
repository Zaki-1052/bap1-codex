# investigations/polycomb/code/plot_residue.py
"""Show the original three-marker nominations, gene-level RNA and position-specific estimates."""
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

from plot_joint import AUB,BLUE,INK,PALE,QUIET,GOLD,TAB,plt,read,save,write
from plot_timing import panel
from methyl_age import age_fit
from side_evidence import chromosome_draws


def combinations(ax):
    book=read(TAB/'residue_rotation_combinations.tsv').set_index('code')
    d=read(TAB/'residue_genes_initial_locations.tsv')
    code=read(TAB/'residue_rotation_codes.tsv.gz')
    assert code.id10.equals(d.id10)
    cond=d.adult_genotype_down.to_numpy(dtype=int)
    selected=code.code_0.to_numpy()
    rng=chromosome_draws(d.chrom.to_numpy())
    out=[]
    order=[7,6,5,3,4,2,1,0]
    ax.set_xlim(-.59,1.29);ax.set_ylim(-.64,8.36)
    for x,title in zip([-.48,-.28,-.08],['K27me1\n↓','K36me3\n↓','K36me2\n↑'],strict=True):
        ax.text(x,8.01,title,ha='center',va='center',size=8.2,color=INK,weight='bold',linespacing=.97)
    ax.text(1.265,7.94,'Down / total',ha='right',va='center',size=9,color=INK,weight='bold')
    for i,k in enumerate(order):
        r=book.loc[k]
        mask=selected==k
        n=mask.sum()
        number=cond[mask].sum()
        assert n==r.n and number==r.RNA_down
        frac=number/n
        y=7-i
        if k==7:
            ax.axhspan(y-.43,y+.43,color='#f6eaf0',lw=0,zorder=0)
        color=AUB if k==7 else BLUE
        for x,flag in zip([-.48,-.28,-.08],[r.me1,r.tri,r.di],strict=True):
            ax.plot(x,y,'o',ms=6.8,mec=color if flag else '#8b9ba8',mew=1.,
                    mfc=color if flag else 'white')
        trial=rng(np.column_stack([mask*cond,mask]))
        assert np.min(trial[:,1])>0
        lo,hi=np.quantile(trial[:,0]/trial[:,1],[.025,.975])
        ax.plot([lo,hi],[y,y],lw=2,color=color,solid_capstyle='round')
        ax.plot(frac,y,'o',ms=7,mec='white',mew=.6,mfc=color)
        ax.text(1.265,y,f'{number} / {n}',ha='right',va='center',color=color if k==7 else INK,
                weight='bold' if k==7 else 'normal',size=9.5)
        out.append(dict(code=k,down=number,n=n,rate=frac,chr_low=lo,chr_high=hi))
    for t in [0,.25,.5,.75,1]:
        ax.vlines(t,-.64,7.45,color=PALE,lw=.7,zorder=0)
    ax.set_yticks([])
    ax.set_xticks([0,.25,.5,.75,1],['0','25','50','75','100'])
    ax.spines['left'].set_visible(False)
    ax.spines['bottom'].set_bounds(0,1)
    ax.set_xlabel('Genes with less adult RNA at FDR < 0.05 (%)',size=10)
    return pd.DataFrame(out)


def samples(ax):
    y=read(TAB/'residue_genes_initial_rna_libraries.tsv.gz')
    z=read(TAB/'residue_genes_initial_rna.tsv')
    def use(x):
        return x[(x.population=='all')&(x.selection=='confirmed')&(x.reference=='others')&
                  (x.method=='matched')&(x.library_set=='held')&(x.arm=='difference')]
    d=use(y).copy()
    assert len(d)==18
    ref=use(z).set_index('age')
    q=[]
    models=age_fit(d,d.score.to_numpy())
    for i,stage in enumerate(['p12','adult']):
        age=d[d.stage==stage]
        change=models[i][0]
        np.testing.assert_allclose(change,ref.at['early' if i==0 else 'adult','estimate'],atol=1.e-8)
        for j,condition in enumerate(['ctrl','mut']):
            s=age[age.condition==condition].sort_values('public_name').copy()
            assert len(s)==(5 if stage=='p12' else 4)
            x=2.7*i+j
            s['x']=x+np.linspace(-.19,.19,len(s))
            color=BLUE if j==0 else AUB
            s['adjusted_mean']=age.score.mean()+(j-.5)*change
            ax.hlines(s.adjusted_mean.iat[0],x-.29,x+.29,color=INK,lw=1.7)
            ax.scatter(s.x,s.score,s=50,c=color,zorder=3,linewidth=.7,edgecolors='white')
            q.append(s)
    ax.set_xlim(-.56,4.26)
    ax.set_xticks([0.,1.,2.7,3.7],['Ctrl','Mut','Ctrl','Mut'])
    ax.set_ylabel('Mean log₂ RNA difference\n44 genes minus 716 other genes',size=10)
    for i,lab in enumerate(['P11–12','Adult']):
        ax.text((.5+2.7*i+.56)/4.82,-.154,lab,transform=ax.transAxes,ha='center',weight='bold',color=QUIET)
    ax.grid(axis='y',lw=.65,color=PALE,zorder=-1)
    ax.set_axisbelow(True)
    return pd.concat(q,ignore_index=True)


def groups(ax,df,labels,xlabel,legend,xticks=None):
    for i,(_,title) in enumerate(labels):
        for j,group in enumerate(['higher','comparison']):
            y=len(labels)-i-1+(.14 if j==0 else -.14)
            r=df[(df.group==group)&(df.category==labels[i][0])].iloc[0]
            color=AUB if j==0 else BLUE
            ax.plot([r.low,r.high],[y,y],lw=2.2,color=color,solid_capstyle='round')
            ax.plot(r.estimate,y,'o',ms=7.5,mew=.7,mec='white',mfc=color)
        if i>0:
            ax.axhline(len(labels)-i-.5,color=PALE,lw=.75,zorder=0)
    ax.set_yticks(np.arange(len(labels))[::-1],[k for _,k in labels],fontsize=9.4)
    ax.set_ylim(-.43,len(labels)-.57)
    ax.axvline(0,lw=.9,color='#8b9ba8',zorder=0)
    if xticks is not None:
        ax.set_xticks(xticks)
    ax.set_xlabel(xlabel,fontsize=9.6)
    ax.spines['left'].set_visible(False)
    ax.tick_params(axis='y',length=0,pad=6)
    ax.legend(handles=[Line2D([],[],color=color,marker='o',label=title,ms=5,lw=1.8)
                  for color,title in zip([AUB,BLUE],legend,strict=True)],
                  loc='lower left',bbox_to_anchor=(-.05,1.01),ncol=2,frameon=False,fontsize=9,
                  borderaxespad=0,handlelength=1.4,columnspacing=1.5)


def run():
    fig=plt.figure(figsize=(12.8,9.6))
    fig.text(.035,.965,'Three intragenic histone changes identify genes with larger RNA losses',
        color=INK,size=17.2,weight='bold',va='top')
    fig.text(.035,.919,'One active H2AK119ub gain per expressed gene in the Bap1 comparison. Histone measurements define the groups.',
        color=QUIET,size=10.9,va='top')
    panel(fig,.035,.866,'A','Adult nuclear RNA in 760 genes','Filled circles mark H3 changes past the cutoff in both sample sets.')
    panel(fig,.551,.866,'B','RNA across the original groups after matching','Library values and adjusted means. Four held adults per genotype.')
    a=combinations(fig.add_axes([.052,.532,.438,.256]))
    b=samples(fig.add_axes([.65,.54,.303,.24]))
    panel(fig,.035,.407,'C','H3K27me3 at three positions','701 genes with all positions measurable. Matched groups from A.')
    panel(fig,.551,.407,'D','Adding the H3K36me2 criterion','Compare genes with both H3K27me1 and H3K36me3 decreases.')
    marker=read(TAB/'residue_gene_check_initial_effects.tsv')
    c=marker[(marker.population=='located')&(marker.method=='matched')&(marker.assay=='adult')&
             marker.group.isin(['higher','comparison'])&marker.location.isin(['local','tss','interior'])].copy()
    assert len(c)==6
    c['category']=c.location
    groups(fig.add_axes([.144,.152,.329,.146]),c,[('local','Selected site'),('tss','Gene start'),('interior','Other interior')],
            'Adult mutant minus control   ·   log₂ density',['All three, 41','Other genes, 660'])
    r=read(TAB/'residue_increment_effects.tsv')
    d=r[(r.criterion=='K36me2')&(r.method=='plus')&(r.library_set=='held')&
         r.arm.isin(['higher','comparison'])].copy()
    assert len(d)==6
    d['category']=d.age;d['group']=d.arm
    groups(fig.add_axes([.662,.152,.293,.146]),d,[('early','P11–12'),('adult','Adult'),('adult_minus_early','Adult − P11–12')],
        'Mutant minus control   ·   log₂ RNA',['Confirmed K36me2 rise','Other'])
    fig.text(.035,.066,'A shows 95% chromosome intervals. C and D show 95% library intervals. D averages weights over 144 overlapping assignments of the same libraries.',
          color=QUIET,size=9.1)
    fig.text(.035,.041,'The 44 genes in the top row of A include 21 H3K27me3 increases. All 44 mutant sites remain below the earlier peak-level reference.',
          color=QUIET,size=9.1)
    for label,t in [('combinations',a),('samples',b),('locations',c),('increment',d)]:
        write(t,TAB/f'residue_plot_{label}.tsv')
    save(fig,'three_marks')


if __name__=='__main__':
    run()
