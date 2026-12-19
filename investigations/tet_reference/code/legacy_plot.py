# investigations/tet_reference/code/legacy_plot.py
"""Demonstrate the coverage threshold artifact on matched autosomes."""
from grid import *
import matplotlib.pyplot as plt
plt.rcParams.update({'font.size':10,'pdf.fonttype':42,'axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':'#75808A','axes.titlelocation':'left','text.color':'#162D41','axes.labelcolor':'#162D41'})
blue='#21668C';red='#BA4932';grey='#67798A'
a=read(D/'plots/visualizations/tables/tet_ko_comparison_matched_genes.tsv')
g=read(O/'legacy_remade.tsv.gz').merge(a[['gene','relative_delta_tet']],on='gene',validate='one_to_one')
f=read(O/'floor.tsv').query("scope=='autosomes_exact'").set_index('spec')
fig,(ax,b)=plt.subplots(1,2,figsize=(10.4,4.9),gridspec_kw={'width_ratios':[1,.95]})
fig.subplots_adjust(left=.09,right=.97,bottom=.29,top=.78,wspace=.47)
fig.text(.035,.935,'The historical threshold turns sparse calls into apparent loss',fontsize=15,weight='bold')
fig.text(.035,.87,'GSE166423   /   19,988 matched autosomal genes   /   Adult Purkinje cells',fontsize=10,color=grey)
for k,label,color in [('wt','Control',blue),('ko','Tet triple KO',red)]:
    x=100*(g['re_mc_'+k]+g['re_hmc_'+k])
    ax.step(np.sort(x),100*np.arange(1,len(x)+1)/len(x),color=color,label=label,lw=2.3)
    frac=100*(x<1).mean()
    ax.scatter(1,frac,s=29,color=color,zorder=3)
    ax.text(1.1,frac-3,f'{frac:.1f}%',color=color,fontsize=10)
ax.axvline(1,color=grey,lw=1,ls='--',zorder=0)
ax.set(xlim=(0,3.2),ylim=(-1,104),ylabel='Genes below cutoff (%)',xlabel='Summed modification per 100 gene bases')
ax.legend(loc='lower right',frameon=False,fontsize=9)
ax.set_title('A   How many genes fall below 1?',fontweight='bold',fontsize=11,pad=9)
for i,(key,color,label) in enumerate([('without_floor',blue,'Same tracks\nwithout floor'),('WT_scaled_to_TKO_density',grey,'Control only\nat KO density'),('ratio_columns',red,'Original\ncalculation')]):
    y=f.loc[key]
    v=100*y.med_diff
    b.barh(i,v,color=color,height=.52)
    b.text(-.8 if v<0 else -1.0,i,f'{v:+.2f}',ha='right',va='center',color='white' if v<0 else color,fontweight='bold')
    b.text(-29,i,label,ha='right',va='center',fontsize=9)
b.set(xlim=(-28,1),ylim=(-.55,2.55),yticks=[],xlabel='Median change in 5hmCG share (points)')
b.spines['left'].set_visible(False)
b.axvline(0,color=grey,lw=.8)
b.set_title('B   Effect of the floor',fontweight='bold',fontsize=11,pad=9)
fig.text(.035,.125,'The middle row keeps the control fraction of 5hmCG fixed and changes only the number of recorded bases per gene.',fontsize=9)
fig.text(.035,.068,'The last row uses 19,796 genes with positive sums in both conditions. Read-depth bias remains possible.',fontsize=9)
for ext in ['pdf','png']:fig.savefig(T/'figures'/('coverage.'+ext),dpi=160,bbox_inches='tight')
