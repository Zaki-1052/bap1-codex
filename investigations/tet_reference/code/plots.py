# investigations/tet_reference/code/plots.py
"""Figures from summary tables. Raw libraries are not genomic replicates."""
from grid import *
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D
plt.rcParams.update({'font.size':10,'pdf.fonttype':42,'axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':'#75808A','axes.titlelocation':'left','text.color':'#162D41','axes.labelcolor':'#162D41'})
blue='#225D8D';red='#AA492A';grey='#657583';ink='#162D41';teal='#11746B'
def save(fig,name):
    for ext in ['pdf','png']:
        fig.savefig(T/'figures'/(name+'.'+ext),dpi=160,bbox_inches='tight',pad_inches=.15)
    plt.close(fig)

def spatial():
    x=read(O/'paired.tsv.gz').query("support=='common' and minimum==1 and window=='coreMinusFlank'")
    s=read(O/'paired_libraries.tsv.gz').query("stage=='adult' and key=='h' and window=='coreMinusFlank'").set_index('group')
    fig,axs=plt.subplots(2,1,figsize=(10.5,7.0),sharex=False)
    fig.subplots_adjust(left=.10,right=.965,top=.8,bottom=.19,hspace=.64)
    fig.text(.03,.95,'Which developmental history separates the spatial responses?',fontsize=15,fontweight='bold')
    fig.text(.03,.90,'5hmCG in adults, mutant minus control at the center minus the same change 0.5–2 kb away',color=grey,fontsize=10.5)
    categories=['pc_early','pc_late','frank_early','frank_late','frank_early_pc_late','frank_late_pc_early']
    labels=['Early','Late','Early','Late','PC late\nFrank early','PC early\nFrank late']
    pos=np.array([0,1,2.55,3.55,5.2,6.4])
    z=x.pivot_table(index='group',columns='key',values='n')
    for a,(label,col,key,lim) in enumerate([('A   Purkinje cells after Tet1/2/3 loss',blue,'pcKO_h',(-13,14)),('B   Math1-Cre cerebellum after Bap1 loss',red,'baKO_h',(-4,6))]):
        ax=axs[a]
        ax.axhline(0,lw=.8,color=grey,zorder=0)
        for cut in [1.775,4.38]:ax.axvline(cut,color='#D7DFE6',lw=.9,zorder=0)
        for j,(p,g) in enumerate(zip(pos,categories)):
            r=x[(x.key==key)&(x.group==g)].iloc[0]
            ax.errorbar(p,r.estimate,yerr=[[r.estimate-r.lo],[r.hi-r.estimate]],color=col,ms=7,fmt='o',lw=2,capsize=3)
            ax.text(p+.17,r.estimate,f'{r.estimate:+.1f}',color=col,fontsize=9,va='center',bbox=dict(facecolor='white',edgecolor='none',pad=0.3))
            if a==1:
                h=s.loc[g]
                differences=[h[f'lib{i+4}']-h[f'lib{i}'] for i in range(8,12)]
                ax.scatter(p+np.linspace(-.22,-.08,4),differences,s=13,color=col,zorder=1,alpha=.65)
        ax.set(ylim=lim,xlim=(-.48,7.1),ylabel='Difference (points)')
        ax.set_title(label,fontsize=11,fontweight='bold',pad=14)
        ax.set_xticks(pos,[lab+(f'\n{int(z.loc[g,key]):,}' if a==1 else '') for lab,g in zip(labels,categories)],fontsize=9)
        ax.tick_params(axis='x',length=0)
        for p,title in [(.5,'PC ATAC'),(3.05,'Frank H3K27ac'),(5.8,'Opposite histories')]:
            ax.text(p,lim[1]-.03*(lim[1]-lim[0]),title,ha='center',va='top',color=ink,fontsize=9,fontweight='bold')
    fig.text(.03,.047,'Numbers under B are paired site counts for both rows. Bars show 95% chromosome resampling intervals at fixed libraries.',fontsize=9)
    fig.text(.03,.013,'Small dots show Bap1 pool differences within sex and batch. One Tet knockout profile limits inference. Each row has its own scale.',fontsize=9)
    save(fig,'spatial')

def cortex():
    z=read(O/'array_heldout.tsv').query("mark=='h' and match=='controls'")
    order=['Hxd','KO','AK']
    labels=['Tet1 HxD','Tet1 KO','Bap1 loss']
    fig,axs=plt.subplots(1,2,figsize=(9.3,4.9))
    fig.subplots_adjust(left=.145,right=.97,top=.735,bottom=.28,wspace=.35)
    fig.text(.025,.935,'Where does a 5hmCG response recur at the same CpGs?',weight='bold',fontsize=14)
    fig.text(.025,.87,'Lower versus upper fifth of the training response. Each cell gives the held-out contrast in points.',fontsize=10,color=grey)
    for k,ax in enumerate(axs):
        d=z[z.test_fold==k].pivot(index='train_score',columns='assay',values='effect').loc[order,order].to_numpy()
        ax.imshow(d,cmap='Blues_r',vmin=-3,vmax=.1,aspect='auto')
        for i,j in np.ndindex(d.shape):
            ax.text(j,i,f'{d[i,j]:+.2f}',ha='center',va='center',fontsize=12,color='white' if d[i,j]<-1.65 else ink)
        ax.set_xticks([0,1,2],labels,fontsize=9)
        ax.set_yticks([0,1,2],labels if k==0 else ['', '', ''],fontsize=9)
        ax.tick_params(length=0)
        ax.set_xlabel('Test experiment',labelpad=7)
        if k==0:ax.set_ylabel('Training experiment',labelpad=10)
        ax.set_title(f'Test half {k+1}   /   {int(z[z.test_fold==k].n_each.iloc[0]):,} CpGs per fifth',fontsize=10,weight='bold',pad=8)
        for spine in ax.spines.values():spine.set_visible(False)
    fig.text(.025,.115,'Tet1 assays use adult cortex. Bap1 uses adult cerebellum. Negative values indicate the same ordering as training.',fontsize=9)
    fig.text(.025,.06,'The two splits reuse samples. Array chips differ between Tet1 KO and controls. See the linked intervals and design audit.',fontsize=9)
    save(fig,'transfer')
if __name__=='__main__':spatial();cortex()
