# investigations/cell_identity/figures.py
"""Reference mixtures and Eomes responses. Show individual laboratory libraries."""
from reference import OUT,HERE
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import matplotlib.ticker as mt
import pandas as pd
import numpy as np

plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,
                     'axes.spines.left':False,'axes.spines.bottom':False,
                     'xtick.major.size':0,'ytick.major.size':0,'axes.titlelocation':'left',
                     'axes.titleweight':'bold','axes.titlepad':11,
                     'axes.edgecolor':'#61707b','text.color':'#17283c','axes.labelcolor':'#17283c',
                     'xtick.color':'#34475b','ytick.color':'#34475b',
                     'pdf.fonttype':42})
gc='#176a71';ubc='#bc5d26';other='#a8b5c0'
ctl='#4065a8';mut='#b84650';dark='#243a52'
early='#246b74';adult='#803a7a'
def tab(name):
    return pd.read_table(OUT/name)
def figsave(fig,key):
    for fmt in ['pdf','png']:
        fig.savefig(HERE/'figures'/f'{key}.{fmt}',dpi=160,facecolor='white',bbox_inches='tight')
    plt.close(fig)
def grid(ax,axis='x'):
    ax.set_axisbelow(True)
    ax.grid(axis=axis,lw=.6,color='#d5dee6')
def legend(cols,names):
    return [Line2D([],[],color=c,lw=0,marker='o',label=s) for c,s in zip(cols,names)]

def identity():
    fig,axes=plt.subplots(2,2,figsize=(12,8.25),gridspec_kw={'wspace':.32,'hspace':.63})
    ax,b,c,d=axes.ravel()
    fig.suptitle('Which nuclei contribute Eomes RNA to a cerebellar sample?',x=.12,y=.998,
                 ha='left',fontsize=17,weight='bold')
    z=tab('cluster_umi.tsv.gz').set_index('gene')
    genes=['Eomes','Hcrtr2','Dnmt1','Samd3','Sln','Hs3st2']
    q=z.loc[genes]
    n=q.sum(axis=1)
    y=np.arange(len(q))
    a=q.Granule/n*100
    h=q.UBC/n*100
    ax.barh(y,a,color=gc,height=.62)
    ax.barh(y,h,left=a,color=ubc,height=.62)
    ax.barh(y,100-a-h,left=a+h,color=other,height=.62)
    for i,k in enumerate(n):ax.text(102,i,f'{k:,}',va='center',size=8)
    ax.set(yticks=y,yticklabels=genes,xlim=(0,118),xticks=[0,25,50,75,100],xlabel='Share of gene UMIs (%)     ·     total at right')
    ax.invert_yaxis()
    ax.set_title('A   Adult atlas  |  Contributions across 611,034 nuclei')
    ax.legend(handles=legend([gc,ubc,other],['Granule','UBC','Other']),frameon=False,
              ncol=3,loc='upper left',bbox_to_anchor=(0,-.18),handletextpad=.2)
    q=tab('by_mouse_region.tsv')
    grid(b,'both')
    for name,g in q.groupby('mouse'):
        b.scatter(g.ubc_freq*100,g.g_cpm,s=25,alpha=.8,label=name)
    b.set(xlabel='UBCs among all nuclei in that dissection (%)',ylabel='Granule Eomes (UMIs per million)')
    b.set_title('B   Adult atlas  |  47 mouse × region samples')
    b.legend(frameon=False,ncol=3,loc='upper center',bbox_to_anchor=(.5,-.17),fontsize=8)
    v=tab('scores.tsv.gz').query("panel=='Eomes'")
    for i,age in enumerate(['p12','adult']):
        g=v.loc[v.stage.eq(age)]
        for j,gt in enumerate(['ctrl','mut']):
            a=g.loc[g.condition.eq(gt)]
            pos=i*2.5+j
            c.scatter(pos+np.linspace(-.17,.17,len(a)),a.score,s=35,color=[ctl,mut][j],alpha=.85)
            c.hlines(a.score.mean(),pos-.27,pos+.27,color=dark,lw=1.7)
    grid(c,'y')
    c.set(xticks=[.5,3],xticklabels=['P11–12\n5 + 5 animals','Adult\n7 + 7 animals'],
          xlim=(-.5,4),ylabel='Eomes log₂(normalized count + 1)')
    c.set_title('C   Lab nuclear RNA  |  Animals and group means')
    c.legend(handles=legend([ctl,mut],['Control','Mutant']),loc='upper right',frameon=False)
    q=tab('effects.tsv').query('adjust==True')
    s=tab('strong_effects.tsv').query("group=='six' and method=='sum' and contrast=='panel'")
    order=['Eomes','UBC_20','six','Eomes_vs_UBC']
    names=['Eomes','Top 20 panel','Six-marker sum','Eomes − top 20']
    for i,(age,col) in enumerate([('p12',early),('adult',adult)]):
        a=q.loc[q.stage.eq(age)].set_index('panel')
        a=pd.concat([a,s.loc[s.stage.eq(age)].set_index('group')]).loc[order]
        d.errorbar(a.delta,np.arange(len(order))-.13+.26*i,xerr=[a.delta-a.lo,a.hi-a.delta],
                   color=col,lw=1.6,fmt='o',ms=5,label=['P11–12','Adult'][i])
    d.set(yticks=range(len(names)),yticklabels=names,ylim=(3.55,-.55),xlabel='Adjusted mutant − control (log₂ units, 95% CI)')
    grid(d);d.axvline(0,color='#6e8196',lw=.85)
    d.legend(frameon=False,loc='upper left',ncol=2,bbox_to_anchor=(0,-.18))
    d.set_title('D   Lab nuclear RNA  |  Eomes versus UBC markers')
    figsave(fig,'identity')

def locus():
    fig=plt.figure(figsize=(12,8.6))
    gs=fig.add_gridspec(2,2,height_ratios=[1,1.1],wspace=.4,hspace=.51)
    a,b,c,d=[fig.add_subplot(p) for p in gs]
    fig.suptitle('Eomes promoter acetylation falls at both ages. Gene-body effects differ.',
                 x=.067,y=.99,ha='left',fontsize=16,weight='bold')
    lib=tab('locus_libraries.tsv.gz')
    e=tab('locus_effects.tsv')
    key=['me3','ub','ac','atac']
    labels=['H3K27me3','H2AK119ub','H3K27ac','ATAC']
    def panel(ax,table,condition,values,marks,names,title,ylab):
        for i,mark in enumerate(marks):
            for j,gt in enumerate(condition):
                q=table.loc[table.mark.eq(mark)&table.condition.eq(gt)]
                pos=i*1.4+j*.45
                if q.empty:continue
                ax.scatter(pos+np.linspace(-.10,.10,len(q)),q[values],s=24,color=[ctl,mut][j],alpha=.86)
                ax.hlines(q[values].mean(),pos-.17,pos+.17,lw=1.4,color=dark)
        grid(ax,'y')
        ax.set(xticks=np.arange(len(marks))*1.4+.225,xticklabels=names,ylabel=ylab)
        ax.set_title(title)
    for ax,age in zip([a,b],['P12','adult']):
        v=lib.query("region=='promoter' and scale=='log2' and stage==@age")
        n=3 if age=='P12' else 4
        panel(ax,v,['ctrl','mut'],'signal',key[:n],labels[:n],
              'A   P12 promoter   ·   4 + 4 per mark' if n==3 else 'B   Adult promoter   ·   4 to 6 per group',
              'Normalized signal (assay-specific units)')
        ax.set_ylim(bottom=0)
    a.legend(handles=legend([ctl,mut],['Control','Mutant']),loc='upper right',frameon=False)
    q=e.query("region=='body' and scale=='percentage_points'")
    for j,(age,col) in enumerate([('P12',early),('adult',adult)]):
        w=q.loc[q.stage.eq(age)].set_index('mark').loc[['mc','hmc','total']]
        d.errorbar(w.delta,np.arange(3)+j*.22,xerr=[w.delta-w.lo,w.hi-w.delta],fmt='o',ms=6,
                   color=col,lw=1.6,label=age.capitalize())
    d.set(yticks=np.arange(3)+.11,yticklabels=['5mCG','5hmCG','Sum'],ylim=(2.55,-.44),
          xlabel='Mutant − control (percentage points, 95% CI)')
    grid(d);d.axvline(0,color='#6e8196',lw=.85)
    d.legend(frameon=False,ncol=2,loc='lower right',bbox_to_anchor=(1,-.30))
    d.set_title('D   Gene-body effects   ·   186 shared CpGs')
    w=tab('locus_dna.tsv.gz').query("region=='body' and mark!='total'").copy()
    w['mark']=w.stage+'_'+w.mark
    panel(c,w,['control','mutant'],'value',['P12_mc','adult_mc','P12_hmc','adult_hmc'],
          ['P12\n5mCG','Adult\n5mCG','P12\n5hmCG','Adult\n5hmCG'],
          'C   Gene body   ·   4 + 4 per age','Mean modified CG (%)')
    c.set_ylim(bottom=0)
    c.text(.03,-.25,'Each point is one library. Bars show group means.',transform=c.transAxes,fontsize=9)
    figsave(fig,'locus')
if __name__=='__main__':
    identity()
    locus()
