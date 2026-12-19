# investigations/tet_reference/code/quality_plot.py
"""Q20 selection by read order in full TKO assays."""
from plots import *
z=read(O/'q20_blocks.tsv').query('mate==1')
fig,axes=plt.subplots(2,2,figsize=(10.2,6.2),sharex=True)
fig.subplots_adjust(left=.11,right=.95,top=.805,bottom=.22,wspace=.17,hspace=.19)
fig.text(.03,.93,'Q20 preferentially excludes C calls early in both TKO libraries',fontsize=15,weight='bold')
fig.text(.03,.87,'R1, exact genomic hits with a mapped mate, before removing repeated fragment endpoints',fontsize=10,color=grey)
for k,(run,name) in enumerate([('SRR13665300','TKO BS'),('SRR13665299','TKO OxBS')]):
    d=z[z.run==run].sort_values('block')
    x=(d.block+.5)*100/16
    a,b=axes[:,k]
    a.set_title(name,fontsize=11,weight='bold',pad=8)
    for ax in [a,b]:
        ax.axvspan(0,25,color='#E6EDEF',zorder=0)
        ax.set_xlim(0,100)
        ax.set_xticks([0,25,50,75,100])
    a.plot(x,100*d.retainC,color=red,marker='o',ms=4,lw=1.6,label='C')
    a.plot(x,100*d.retainT,color=blue,marker='s',ms=3.7,lw=1.4,label='T')
    a.set_ylim(45,101)
    b.plot(x,d.shift_pp,color=teal,lw=1.6,marker='o',ms=3.8)
    b.axhline(0,lw=.8,color=grey)
    b.set_ylim(-14,1);b.set_xlabel('Order in archive (%)')
    if k==0:
        a.set_ylabel('Calls passing Q20 (%)')
        b.set_ylabel('Change in C (points)')
        a.legend(loc='lower right',frameon=False,ncols=2)
    else:
        a.set_yticklabels([]);b.set_yticklabels([])
fig.text(.03,.09,'Each point represents 1/16 of the spots. Lower panels show the observed C fraction with Q20 minus the fraction without it.',fontsize=9)
fig.text(.03,.043,'Shading marks the quarter omitted in the late-read sensitivity analysis. The two assays do not cover identical sites.',fontsize=9)
save(fig,'quality')
