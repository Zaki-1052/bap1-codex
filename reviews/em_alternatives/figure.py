# reviews/em_alternatives/figure.py
"""Compare the local rescaling test to an exact latent-state counterexample at aggregate means."""
from pathlib import Path
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import pandas as pd
import numpy as np

HERE=Path(__file__).resolve().parent
OUT=HERE/'results'
print('matplotlib',mpl.__version__)
mpl.rcParams.update({'font.size':10,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,
                   'axes.edgecolor':'#60707b','text.color':'#20303d','axes.labelcolor':'#20303d',
                   'xtick.color':'#20303d','ytick.color':'#20303d'})
t=pd.read_csv(OUT/'local.tsv',sep='\t')
d=t[(t.group=='gain')&(t.minimum==3)&(t.separation=='all')&(t.orientation=='other_sex')].set_index('metric')
m=pd.read_csv(OUT/'mixture_examples.tsv',sep='\t')
r=m[m.pair=='average'].iloc[0]
curve=np.linspace(0,1,401)
theta=r.conditional_OR
gap=lambda x:x*theta/(1+(theta-1)*x)-x
np.testing.assert_allclose(gap(r.ctrl_U),r.ctrl_F-r.ctrl_U)
np.testing.assert_allclose(r.mix_prob_low*gap(r.low_U)+r.mix_prob_high*gap(r.high_U),r.mut_F-r.mut_U)
pd.DataFrame({'other_percent':curve*100,'gap_pp':100*gap(curve)}).to_csv(OUT/'constant_odds_curve.tsv',index=False,sep='\t')
fig,(a,b)=plt.subplots(1,2,figsize=(11.2,4.5))
fig.subplots_adjust(left=.175,bottom=.24,top=.82,right=.98,wspace=.34)
colors=['#44839f','#125373','#dc9048','#b45712']
markers=['o','^','o','^']
pairs=['M1','M2','F1','F2']
for y,k in zip([2.,1.,0.],['gap_ratio','neighbor_ratio','ratio_of_products']):
    vals=d.loc[k]
    a.errorbar(vals.value,y,xerr=[[vals.value-vals.chr_lo],[vals.chr_hi-vals.value]],fmt='D',
                color='#172d3b',capsize=3,markersize=5,lw=1.6,zorder=4)
    for i,pair in enumerate(pairs):
        a.plot(vals[pair],y+[.24,.12,-.12,-.24][i],marker=markers[i],color=colors[i],ms=5)
    a.text(.84,y,f'{vals.value:.3f}',ha='center',va='center',fontsize=10)
a.set_yticks([2,1,0],['Strand gap\nat one CpG','Difference between\nneighboring CpG means','Ratio of\ncross-products'])
a.set_xlim(.60,1.035)
a.set_ylim(-.45,2.45)
a.set_xlabel('Ratio   (top two show mutant / control)',labelpad=6)
a.axvline(1.,color='#778893',lw=1,ls='--')
a.grid(axis='x',color='#dae1e8',lw=.65)
a.tick_params(axis='y',length=0,pad=8)
a.set_axisbelow(True)
a.spines['left'].set_visible(False)
legend=[Line2D([],[],marker=markers[i],color=colors[i],ls='none',label=p,markersize=5) for i,p in enumerate(pairs)]
legend+=[Line2D([],[],color='#172d3b',marker='D',label='Mean and chromosome interval',markersize=4)]
a.legend(handles=legend,loc='upper center',bbox_to_anchor=(.39,-.205),frameon=False,ncol=5,columnspacing=.6,
          handletextpad=.35,handlelength=1.25,fontsize=8.5)
a.set_title('A   Strand gaps shrink more than local contrasts',loc='left',fontweight='bold',fontsize=12,pad=27)
a.text(0,1.045,'Normal gains, 33,317–35,477 adjacent pairs per comparison',transform=a.transAxes,fontsize=9)
b.plot(100*curve,100*gap(curve),lw=2,color='#38726c')
points=100*np.array([r.low_U,r.high_U])
b.plot(points,100*gap(points/100),ls='--',lw=1.3,color='#8a8f92')
b.scatter(points,100*gap(points/100),marker='s',color='white',edgecolor='#536d73',s=50,zorder=4)
b.scatter(100*r.ctrl_U,100*(r.ctrl_F-r.ctrl_U),color='#175478',s=50,zorder=6)
b.scatter(100*r.mut_U,100*(r.mut_F-r.mut_U),color='#b45712',s=55,marker='D',zorder=6)
for x,y,label,col,dx,dy in [
    (r.low_U,gap(r.low_U),'Low state\n32.25%','#405967',-42,14),
    (r.high_U,gap(r.high_U),'High state\n67.75%','#405967',-40,-35),
    (r.ctrl_U,r.ctrl_F-r.ctrl_U,'Control\n8.72 pp','#175478',10,6),
    (r.mut_U,r.mut_F-r.mut_U,'Mutant\n5.51 pp','#b45712',-54,-28)]:
    b.annotate(label,xy=(100*x,100*y),xytext=(dx,dy),textcoords='offset points',color=col,fontsize=9)
b.text(46,12.45,'Fixed odds ratio 1.552',color='#38726c',ha='center',fontsize=9)
b.set_xlim(0,100)
b.set_ylim(0,13.2)
b.set_xlabel('Modified fraction on the other strand (%)',labelpad=6)
b.set_ylabel('Favored minus other strand (pp)',labelpad=6)
b.grid(axis='y',color='#dae1e8',lw=.65)
b.set_axisbelow(True)
b.set_title('B   A mixture can match the mean gap',loc='left',fontweight='bold',fontsize=12,pad=27)
b.text(0,1.045,'Strong DNMT3A preference at 20,797–21,849 normal-gain CpGs',transform=b.transAxes,fontsize=9)
b.text(.5,-.235,'Open squares show hypothetical states. Their weights are illustrative.',transform=b.transAxes,
       fontsize=8.5,ha='center')
for ext in ['pdf','png']:
    fig.savefig(HERE/('alternatives.'+ext),dpi=165,bbox_inches='tight',pad_inches=.18)
