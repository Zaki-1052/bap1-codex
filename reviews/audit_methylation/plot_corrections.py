# research/reviews/audit_methylation/plot_corrections.py
"""Read the existing audit tables and draw the three decisive denominator corrections."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

HERE=Path(__file__).resolve().parent
parser=argparse.ArgumentParser()
parser.add_argument('--results',type=Path,default=HERE/'results')
parser.add_argument('--output',type=Path,default=HERE/'figures')
args=parser.parse_args()
R=args.results
FIG=args.output
FIG.mkdir(parents=True,exist_ok=True)
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,
                     'axes.titleweight':'bold','pdf.fonttype':42,'figure.dpi':160})
fig,ax=plt.subplots(2,2,figsize=(11.8,8.2),constrained_layout=True)
a,b,c,d=ax.ravel()
# Direction-specific prevalences, with the full DMR denominators in the labels.
x=pd.read_table(R/'overlap_categories.tsv').query("population=='legacy_q_dedup_inclusive'")
x=x.set_index('methylation').loc[['hyper','hypo','below_threshold']]
labels=['Higher mCG\n(n=7,513)','Lower mCG\n(n=3,262)','mCG q≥.05\n(n=10,194)']
left=np.arange(3)
colors=['#C45B32','#4877A9','#8B6598']
for j,(cat,name) in enumerate([('up_only','Gain only'),('down_only','Loss only'),('both','Both')]):
    n=x[cat].to_numpy();rate=n/x.N.to_numpy()*100
    a.bar(left+(j-1)*.24,rate,.22,label=name,color=colors[j])
    for p,k,r in zip(left+(j-1)*.24,n,rate):
        a.text(p,r+.25,str(k),ha='center',va='bottom',fontsize=8)
a.set_xticks(left,labels);a.set_ylim(0,9.6)
a.set_ylabel('Percent of tested gene records')
a.legend(frameon=False,loc='upper right',ncol=1,fontsize=8)
a.set_title('A   GST overlap with mCG DMRs',loc='left')
a.text(.02,.97,'Neither: 6,880 / 2,900 / 9,985',transform=a.transAxes,ha='left',va='top',fontsize=8)
# OR comparisons as plotted by both independent implementations.
o=pd.read_table(R/'overlap_odds.tsv').query("population=='legacy_q_dedup_inclusive'")
o=o.set_index('estimand').loc[['any_up','any_down','up_only_given_unambiguous']]
b.axvline(1,color='0.6',lw=1,ls='--')
b.errorbar(o.conditional_OR,[2,1,0],
    xerr=[o.conditional_OR-o.ordinary_CI_low,o.ordinary_CI_high-o.conditional_OR],
    fmt='o',color='#344D64',capsize=3)
b.set_yticks([2,1,0],['Any gain','Any loss','Gain only vs loss only'])
b.set_xscale('log');b.set_xlim(.15,14)
b.set_xlabel('Odds ratio (higher vs lower mCG DMR)')
b.set_title('B   GST overlap odds ratios',loc='left')
b.set_ylim(-.44,2.25)
b.text(.02,.1,'Exactly one GST direction in row 3',transform=b.transAxes,fontsize=8)
# Cache eligibility correction.
z=pd.read_table(R/'coordinated_GST_enrichment_revisions.tsv')
pos=np.arange(len(z))[::-1]
c.axvline(1,color='0.6',lw=1,ls='--')
c.errorbar(z.OR,pos,xerr=[z.OR-z.CI_low,z.CI_high-z.OR],fmt='o',capsize=3,color='#344D64')
c.scatter(z.OR.iloc[0],pos[0],color='#B04B3F',zorder=3)
c.set_yticks(pos,['Original selected cache','Old measured cache only','All measured, nearest GST','All measured, any GST gain'])
c.set_xscale('log');c.set_xlim(.5,10)
c.set_xlabel('Odds ratio for coordinated CG and GST gain')
c.set_title('C   §74 joint measurement eligibility',loc='left')
c.set_ylim(-.5,3.3)
# The opposite-direction ratio result.
q=pd.read_table(R/'ratio_model_revisions.tsv').set_index('population').loc[
    ['legacy_ratio_finite','canonical_only','reverse_only']]
labels=['Pooled reciprocal\n(n=12,149)','mC↑ / hmC↓\n(n=8,991)','mC↓ / hmC↑\n(n=3,158)']
d.axhline(0,lw=1,color='0.6')
d.bar(range(3),q.rho_ratio,color=['#929292','#A65333','#4877A9'],width=.65)
for i,value in enumerate(q.rho_ratio):
    d.text(i,value+(.011 if value>=0 else -.012),f'{value:+.3f}',ha='center',va='bottom' if value>=0 else 'top')
d.set_xticks(range(3),labels);d.set_ylim(-.25,.19)
d.set_ylabel('Spearman ρ, change ratio vs GST fold')
d.set_title('D   §71 ratio associations by direction',loc='left')
fig.suptitle('Legacy methylation and GST-MeCP2: denominator and definition corrections',fontsize=14,fontweight='bold')
fig.savefig(FIG/'denominator_corrections.pdf')
fig.savefig(FIG/'denominator_corrections.png')
