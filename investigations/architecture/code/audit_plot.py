# investigations/architecture/code/audit_plot.py
"""Show the count table diagnostic and cross-study consequence."""
from plots import *
def plot():
    data=read('boundary_audit.tsv.gz')
    f,ax=plt.subplots(1,3,figsize=(13,4.7),gridspec_kw={'width_ratios':[1,1,1.28]})
    f.subplots_adjust(left=.08,right=.992,bottom=.256,top=.738,wspace=.39)
    f.text(.025,.925,'A mismatch between boundary counts and genomic rows',fontsize=16,weight='bold')
    f.text(.025,.842,'Mouse Table S6 from Tan et al. (Science, 2023) contains 41,028 tests across 15 structural types.',fontsize=11)
    x=data['chi-squared'].to_numpy();y=data.recomputed.to_numpy()
    for j,title in enumerate(['A    Same row','B    Sorted statistics']):
        a=ax[j]
        style(a,title)
        if j==0:
            a.hexbin(x,y,xscale='log',yscale='log',gridsize=46,bins='log',mincnt=1,cmap='viridis',rasterized=True)
        else:
            a.scatter(np.sort(x),np.sort(y),s=6,c=CTL,rasterized=True)
            a.set_xscale('log');a.set_yscale('log')
        a.plot([30,1400],[30,1400],ls='--',color='#98372e',alpha=.96,lw=1)
        a.set_xticks([50,100,300,1000],['50','100','300','1000'])
        a.set_yticks([50,100,300,1000],['50','100','300','1000'])
        a.set_xlabel('Printed χ²')
        a.set_ylabel('Recomputed χ²')
        a.set_xlim(30,1400);a.set_ylim(30,1400)
    a=ax[2]
    style(a,'C    Agreement with bulk Hi-C')
    for file,name,clr in [('boundary_effects.tsv','As printed',GRAY),('recovered_effects.tsv','Reassigned',CTL)]:
        t=read(file)
        t=t.rename(columns={'cov':'model'})
        t=t[(t.scheme=='ice')&(t.axis=='mature')&(t.contrast=='controlAge')&t.model.isin(['none','plain'])]
        a.plot(t.k*25,t.pearson,marker='o',c=clr,label=name,lw=1.7)
    a.set_xticks([100,200,400])
    a.set_xlabel('Crossing window per side (kb)')
    a.set_ylabel('Correlation of age changes')
    a.legend(frameon=False,fontsize=9,loc='upper left')
    f.text(.023,.066,'A–B compare the same statistics in table order and after sorting. C compares the S4 minus S2 boundary fraction with control adult minus P13 insulation.\nOnly unique matches were used after reassignment. Correlations use all eligible loci for each flank width.',fontsize=9.8,va='center')
    finish(f,'boundary_check')
if __name__=='__main__':plot()
