# reviews/audit_contacts/plot.py
"""Display tested-set comparisons, separating effect estimates from significance claims."""
from pathlib import Path
import sys
import pandas as pd
import numpy as np
import matplotlib as mpl
from matplotlib import pyplot as plt
from matplotlib.colors import LinearSegmentedColormap,Normalize
from matplotlib.patches import Rectangle

out=Path(sys.argv[1])
d=pd.read_table(out/'estimates.tsv')
print(pd.__version__,np.__version__,mpl.__version__)
mpl.rcParams.update({'font.family':'DejaVu Sans','svg.fonttype':'none','pdf.fonttype':42})
ink='#112F44'
cmap=LinearSegmentedColormap.from_list('effects',['#205488','#a1c9db','#faf8f2','#e8b09a','#982D20'])
norm=Normalize(-3.2,3.2)
labels={'K119ub':'H2AK119ub','K27ac':'H3K27ac','K27me3':'H3K27me3','ATAC':'ATAC','DEG':'RNA','loops':'Loop anchor','TAD':'TAD inclusion'}
descriptions={'loops_up':'Gained\nloop','loops_down':'Lost\nloop','loops_invariant':'Other\nloop',
              'TAD_up':'TAD inclusion\nincreased','TAD_down':'TAD inclusion\ndecreased',
              'A_cmpt':'Control\nA','B_cmpt':'Control\nB','PC1_up':'PC1\nincreased','PC1_down':'PC1\ndecreased'}
common=[k+'_'+g for k in ['ATAC','K27ac','K27me3','K119ub','DEG'] for g in ['up','down']]
comp=['A_cmpt','B_cmpt','PC1_up','PC1_down']
def column(fig,d,qs,ts,bottom,height):
    x=fig.add_axes([.318,bottom,.637,height])
    x.set_xlim(0,len(ts));x.set_ylim(len(qs),0);x.set_axis_off()
    def label(xpos,ypos,text,size=9,weight='normal',align='center',color=ink):
        x.text(xpos,ypos,text,fontsize=size,fontweight=weight,ha=align,va='center',color=color)
    label(-.445*len(ts),-.6,'Query',9,'bold','left')
    label(-.015*len(ts),-.6,'Query / other',8,'bold','right')
    for j,t in enumerate(ts):label(j+.5,-.6,descriptions[t],8.5,'bold')
    for i,q in enumerate(qs):
        name,sign=q.split('_')
        direction={'up':'↑','down':'↓','invariant':'(other)'}[sign]
        z=d[d['query']==q].set_index('target')
        assert set(z.index)==set(ts) and z.n.nunique()==z.comparison_n.nunique()==1
        label(-.445*len(ts),i+.5,labels[name]+' '+direction,9,'normal','left')
        label(-.015*len(ts),i+.5,f'{z.n.iloc[0]:,} / {z.comparison_n.iloc[0]:,}',8,'normal','right')
        for j,t in enumerate(ts):
            r=z.loc[t]
            changed=r.log2OR*r.archived_log2OR<0
            x.add_patch(Rectangle((j+.008,i+.018),.984,.964,facecolor=cmap(norm(r.log2OR)),
                                  edgecolor=ink if changed else 'none',linewidth=1.5))
            txt='white' if abs(r.log2OR)>2.25 else ink
            label(j+.5,i+.32,f'{r.log2OR:+.2f}'.replace('-','−'),9.5,'bold',color=txt)
            label(j+.5,i+.73,f'{r.pct:.1f} / {r.comparison_pct:.1f}',7.5,color=txt)
for k in ['1C','2E']:
    fig=plt.figure(figsize=(10,9.5),facecolor='white')
    z=d[d.panel==k]
    top=['TAD_up','TAD_down',*comp] if k=='1C' else ['loops_up','loops_down','loops_invariant']
    end=['TAD_up','TAD_down'] if k=='1C' else ['loops_up','loops_down','loops_invariant']
    title='Domain and compartment overlaps' if k=='1C' else 'Loop anchor overlaps'
    fig.text(.035,.955,'Adult cerebellum    /    Figure '+k+'    /    Bap1 cKO versus control',fontsize=10,color='#355e76',fontweight='bold')
    fig.text(.035,.918,title,fontsize=18,fontweight='bold',color=ink)
    fig.text(.035,.886,'Each cell gives the log₂ odds ratio above the percent overlapping in the query and in other tested regions of the same assay.',fontsize=9,color=ink)
    column(fig,z,common,top,.416,.405)
    column(fig,z,end,comp,.349-.0405*len(end),.0405*len(end))
    bar=fig.add_axes([.318,.157,.637,.018])
    fig.colorbar(mpl.cm.ScalarMappable(norm=norm,cmap=cmap),cax=bar,orientation='horizontal',ticks=np.arange(-3,4))
    bar.tick_params(labelsize=8,colors=ink)
    fig.text(.035,.159,'log₂ odds ratio',color=ink,fontsize=9,fontweight='bold')
    fig.text(.035,.100,'Outlines mark estimates that changed sign from the archived display. The revised comparisons use one row per tested region.',fontsize=9,color=ink)
    fig.text(.035,.073,'Arrows indicate increases and decreases. PC1 shifts need not cross zero. A feature may overlap multiple targets.',fontsize=9,color=ink)
    foot='Other loops have FDR ≥ 0.05. RNA uses gene bodies. Loop anchors are distinct genomic intervals.' if k=='2E' else 'TAD inclusion uses whole domains. RNA uses gene bodies. Control A and B use positive and negative PC1, respectively.'
    fig.text(.035,.046,foot,fontsize=9,color=ink)
    for ext in ['png','pdf','svg']:fig.savefig(out/f'panel_{k}.{ext}',dpi=150)
    print(k,len(z),'cells',sum(z.log2OR*z.archived_log2OR<0),'sign reversals')
    plt.close(fig)
