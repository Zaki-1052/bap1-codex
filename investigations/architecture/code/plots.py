# investigations/architecture/code/plots.py
"""Matched regions, study provenance and interaction estimates."""
from common import *
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
from matplotlib import rcParams
rcParams.update({'font.family':'DejaVu Sans','font.size':10.5,'axes.titleweight':'bold','axes.titlesize':12,
                 'axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':'#8294a3',
                 'ytick.color':'#314354','xtick.color':'#314354','axes.labelcolor':'#314354',
                 'text.color':'#172933','pdf.fonttype':42,'svg.fonttype':'none'})
CTL='#056965';MUT='#b94d25';PURPLE='#684fa0';GRAY='#667888'
def finish(f,name):
    for fmt in ('png','pdf','svg'):
        f.savefig(A/'figures'/(name+'.'+fmt),dpi=185,bbox_inches='tight',facecolor='white')
    plt.close(f)
def style(ax,title):
    ax.set_title(title,loc='left',pad=13)
    ax.grid(axis='y',color='#dadee5',alpha=.7,lw=.6)
    ax.set_axisbelow(True)
    ax.yaxis.set_major_locator(MaxNLocator(5))
    ax.tick_params(length=3)
def matched():
    m=read('matched.tsv.gz').query("form=='mid'")
    d=read('reference.tsv.gz').set_index('idx')
    q=read('matched_samples.tsv').query("match=='mid' and mode=='value'")
    est=read('matched_effects.tsv').query("match=='mid' and mode=='value' and contrast=='interaction'").set_index('assay')
    f,ax=plt.subplots(2,3,figsize=(13.1,7.7))
    f.subplots_adjust(left=.076,right=.985,bottom=.143,top=.80,hspace=.67,wspace=.39)
    f.text(.04,.951,'Compartment separation develops in both genotypes',weight='bold',fontsize=18)
    f.text(.04,.906,'Each panel shows the mean difference between 213 matched pairs of 1 Mb regions. Subtract the region losing partner CpG density\nfrom the region gaining it in normal granule cells between P14 and P56.',fontsize=11.2,va='top',linespacing=1.35)
    a=ax.flat[0]
    style(a,'A    Normal granule cells')
    age=[0,3,7,10,14,17,21,28,56,175,385,637]
    out=[]
    for cohort,ages,clr in [('B',age,PURPLE),('F',[0,14,21,56],GRAY)]:
        y=[]
        for day in ages:
            key='raw_'+cohort+str(day)
            delta=d.loc[m.gain_idx,key].mean()-d.loc[m.loss_idx,key].mean()
            y.append(delta)
            out.append([cohort,day,delta])
        a.plot(np.log2(np.array(ages)+2),y,marker='o' if cohort=='B' else '^',color=clr,
               markersize=5,lw=2 if cohort=='B' else 1.4,label='C57BL/6J' if cohort=='B' else 'F1 hybrids')
    write(pd.DataFrame(out,columns=['cohort','day','delta']),'matched_reference.tsv')
    ticks=np.array([0,7,14,28,56,175,637])
    a.set_xticks(np.log2(2+ticks),[str(v) for v in ticks])
    a.set_xlabel('Postnatal day (log₂ of day + 2)')
    a.set_ylabel('Partner CpGs per Mb')
    a.legend(frameon=False,fontsize=9,loc='upper left',handlelength=1.3)
    keys=[('pc','B    Compartment PC1','PC1 units'),('u10_near','C    Ultra-long cis preference','log₂ (≥10 Mb / 1–9 Mb)'),
          ('hmc','D    5hmCG','Percentage points'),('mc','E    5mCG','Percentage points'),('total','F    Classified CG sum','Percentage points')]
    for i,(name,title,unit) in enumerate(keys,1):
        a=ax.flat[i]
        style(a,title)
        y=q[q.assay==name]['diff'].to_numpy()
        values=np.split(y,4)
        for phase,clr in [(0,CTL),(1,MUT)]:
            pts=values[phase::2]
            xp=np.arange(2)+(phase-.5)*.14
            a.plot(xp,[v.mean() for v in pts],color=clr,lw=1.8,alpha=.95)
            for x,v in zip(xp,pts):
                a.scatter(x+np.linspace(-.05,.05,len(v)),v,c=clr,edgecolor='white',lw=.6,s=41,zorder=4)
        a.set_xticks([0,1],['P13' if i<=2 else 'P12','Adult'])
        a.set_xlim(-.21,1.21)
        a.margins(y=.13)
        a.set_ylabel(unit)
        row=est.loc[name]
        a.text(.5,-.24,f'Interaction  {row.estimate:+.3f}  [{row.lo:+.3f}, {row.hi:+.3f}]',ha='center',
                transform=a.transAxes,fontsize=9.7)
    for a in ax.flat:
        if a.get_ylim()[0]<0<a.get_ylim()[1]:a.axhline(0,color=GRAY,lw=.8,ls='--')
    f.legend([Line2D([0],[0],color=c,marker='o',lw=1.8) for c in [CTL,MUT]],['Control','Bap1 mutant'],
             ncol=2,frameon=False,loc='lower left',bbox_to_anchor=(.05,.002))
    f.text(.34,.03,'Panels B–F show bulk libraries (Hi-C n = 3, evoC n = 4 per group). Lines join group means.\nInteraction is adult minus early genotype difference, with a 95% library interval.',va='center',fontsize=10)
    finish(f,'matched')

def regional():
    table=read('within_regions.tsv')
    selected=['all','outside','coding','long','intergenic','remote','follow','follow_small','small']
    names=['All common dyads','Away from peaks and islands','Inside coding genes','Inside long coding genes','Intergenic, away from peaks','Far from all genes and peaks',
           'Both PC1 trends agree','Also small genotype shifts','All small PC1 shifts']
    f,ax=plt.subplots(1,3,figsize=(12.5,5.4))
    f.subplots_adjust(left=.289,right=.974,bottom=.27,top=.76,wspace=.25)
    f.text(.035,.93,'The 5hmCG difference extends beyond coding genes',weight='bold',size=17)
    f.text(.035,.86,'Changes in the contrast between normal granule cell trajectory groups, measured in percentage points of CG sites.',size=11)
    for j,(col,clr,title) in enumerate(zip(['hmc','mc','total'],[PURPLE,'#17746F','#B15730'],['5hmCG','5mCG','Classified sum'])):
        s=table[(table.measure==col)&(table.contrast=='interaction')].set_index('mask').loc[selected]
        a=ax[j];y=np.arange(len(s))
        a.set_title(title,pad=12,weight='bold')
        a.set_ylim(len(s)-.4,-.6)
        a.set_yticks(y,[label+'   '+str(n) for label,n in zip(names,s.pairs)] if not j else ['']*len(s))
        a.spines['left'].set_visible(False);a.tick_params(axis='y',length=0)
        a.axvline(0,color=GRAY,ls='--',lw=.8)
        for k in [1.5,5.5]:a.axhline(k,color='#cbd4da',lw=.8)
        a.hlines(y,s.chr_lo,s.chr_hi,lw=1.4,color=GRAY)
        a.hlines(y,s.lo,s.hi,lw=4,color=clr)
        a.scatter(s.estimate,y,color=clr,s=27,zorder=4)
        a.xaxis.set_major_locator(MaxNLocator(4))
        a.set_xlabel('Genotype × age (pp)')
    f.text(.035,.142,'Counts are region pairs with ≥100 common dyads per arm. Thick lines show 95% library intervals. Thin lines resample chromosomes.',size=10.3)
    f.text(.035,.088,'The last three rows use the local 25 kb PC1. Agreement requires the normal direction in both genotypes. Small shifts have |mutant − control| < 0.1\nat both ages. Region sets overlap. The full report gives the peak and gene exclusions.',size=10.1,va='top')
    finish(f,'contexts')
if __name__=='__main__':matched();regional()
