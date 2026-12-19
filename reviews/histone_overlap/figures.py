# reviews/histone_overlap/figures.py
"""Show both denominators for the claims and the dependence on opportunity to overlap."""
from pathlib import Path
import numpy as np
import pandas as pd
from matplotlib import pyplot as plt
import matplotlib as mpl
import sys

mpl.rcParams.update({'pdf.fonttype':42,'svg.fonttype':'none','font.family':'DejaVu Sans'})
out=Path(sys.argv[1])
out.mkdir(exist_ok=False)
data=pd.read_table('comparisons/effects.tsv')
rates=pd.read_table('comparisons/ATAC_rates.tsv')
print(mpl.__version__,np.__version__,pd.__version__)
ink='#163347'
colors=['#157475','#ae4a2c']
def text(x,y,s,size=10,bold=False,color=ink,align='left'):
    fig.text(x,y,s,fontsize=size,color=color,fontweight='bold' if bold else 'normal',va='center',ha=align)
def save(name):
    for ext in ['png','pdf','svg']:fig.savefig(out/(name+'.'+ext),dpi=140,facecolor='white')
    plt.close(fig)
def panel(v,y0,height,axis,legend,cols,unit):
    n=len(v)
    h=height/n
    ax=fig.add_axes([.62,y0,.22,height])
    ax.set_ylim(n-.5,-.5);ax.set_xlim(axis)
    ax.axvline(0,color='#6a7884',lw=1)
    ax.set_yticks([])
    ax.set_xticks(np.linspace(*axis,5))
    ax.tick_params(length=0,pad=4,labelsize=8,colors=ink)
    for q in ax.spines.values():q.set_visible(False)
    for x,name,alignment in zip([.038,.382,.533,.73,.915],cols,['left','center','center','center','center']):
        text(x,y0+height+h*.42,name,9,True,align=alignment)
    for i,row in enumerate(v):
        c=colors[row['group']]
        if i==n//2:
            fig.add_artist(plt.Line2D([.035,.98],[y0+height-i*h]*2,transform=fig.transFigure,color='#bccbd3',lw=.9))
        yy=y0+height-(i+.5)*h
        text(.04,yy,row['label'],9.8,False,c)
        text(.382,yy,f"{row['a']:,} / {row['b']:,}",9.2,align='center')
        text(.533,yy,f"{row['c']:,} / {row['d']:,}",9.2,align='center')
        val,low,high=row['estimate'],row['low'],row['high']
        assert axis[0]<=low<=val<=high<=axis[1]
        ax.errorbar(val,i,xerr=np.array([[val-low],[high-val]]),fmt='o',color=c,elinewidth=1.8,markersize=5)
        text(.915,yy,f"{val:+.2f}".replace('-','−'),10,True,c,align='center')
    return pd.DataFrame(v).assign(unit=unit)
def effect(rec,description,group):
    return dict(label=description,group=group,a=rec.hits,b=rec.n,c=rec.ref_hits,d=rec.ref_n,estimate=rec.log2OR,low=rec.low,high=rec.high)
def contrast(rec,description,group):
    return dict(label=description,group=group,a=rec.hits1,b=rec.n1,c=rec.hits2,d=rec.n2,estimate=rec.estimate,low=rec.low,high=rec.high)
def select(table,**keys):
    keep=np.ones(len(table),bool)
    for field,v in keys.items():keep&=table[field].eq(v)
    assert keep.sum()==1,keys
    return table.loc[keep].iloc[0]

fig=plt.figure(figsize=(10.6,7.1))
text(.036,.955,'S1G    /    H2AK119ub changes from P12 to adulthood and in adult mutants',11,True)
text(.036,.898,'The result for loss depends on which regions were tested',17,True)
text(.036,.845,'Each row compares the chance of an adult mutant call in the indicated direction at developmental peaks versus all other tested peaks.',9.4)
view=[]
for i,(g,title) in enumerate([('up','Gain'),('dn','Loss')]):
    for mode,pop,sub in [('full','all','All developmental peaks'),('full','target','Adult test available'),('full','reciprocal','Reciprocal peak pairs'),('summit','reciprocal','Reciprocal summits')]:
        z=select(data,geometry=mode,query='Dev',target='GenoLate',direction=g,response=g,population=pop)
        view.append(effect(z,title+'   ·   '+sub,i))
values=panel(view,.235,.51,(-2,2),None,['Developmental change','Query','Other peaks','log₂ odds ratio','Estimate'],'log2OR')
values.to_csv(out/'development.tsv',sep='\t',index=False)
text(.035,.142,'Only 4,893 of 12,969 developmental losses touch an adult tested interval. All-peak rates count missing adult calls as misses.',9.5)
text(.035,.104,'Reciprocal pairs maximize shared bases in both directions. Overlapping peaks can have different summits.',9.5)
text(.035,.061,'Bars show the middle 95% of 10,000 whole-chromosome resamples with assay calls held fixed.',9.5)
save('development')

fig=plt.figure(figsize=(10.6,8.5))
text(.036,.963,'4M    /    Adult Bap1 mutant versus control',11,True)
text(.036,.918,'ATAC and the direction of histone change',17,True)
text(.036,.872,'A     How often do ATAC changes overlap another differential peak?',11,True)
view=[]
for i,(g,title,opp) in enumerate([('up','ATAC ↑','dn'),('dn','ATAC ↓','up')]):
    for mark,label,outcome in [('K27ac','H3K27ac',g),('K27me3','H3K27me3',opp),('GenoLate','H2AK119ub','up'),('GenoLate','H2AK119ub','dn')]:
        z=select(data,geometry='cap',query='ATAC',target=mark,direction=g,response=outcome,population='all')
        view.append(effect(z,title+'   ·   '+label+(' ↑' if outcome=='up' else ' ↓'),i))
top=panel(view,.532,.277,(-4,4),None,['ATAC and target','Query','Other ATAC','log₂ odds ratio','Estimate'],'log2OR')
text(.036,.446,'B     Among paired peaks, how often does ATAC change at H2AK119ub gains versus losses?',11,True)
view=[]
for i,(g,title) in enumerate([('up','ATAC ↑'),('dn','ATAC ↓')]):
    for mode,label in [('cap','Capped peaks'),('full','Full peaks'),('summit','Summit windows')]:
        z=select(rates,direction=g,geometry=mode)
        view.append(contrast(z,title+'   ·   '+label,i))
bottom=panel(view,.185,.20,(-4,8),None,['ATAC change','H2AK119ub ↑','H2AK119ub ↓','Difference in points','Estimate'],'points')
pd.concat([top,bottom],ignore_index=True).to_csv(out/'adult.tsv',sep='\t',index=False)
text(.036,.108,'A compares each query with remaining tested ATAC peaks. B compares two percentages directly on reciprocal overlaps.',9.3)
text(.036,.078,'Bars show the middle 95% of 10,000 whole-chromosome resamples. Full and capped peak estimates use many of the same loci.',9.3)
text(.036,.048,'A similar percentage in B does not imply that the two histone groups have the same size or prove equivalent effects.',9.3)
save('adult')
print('PASS')
