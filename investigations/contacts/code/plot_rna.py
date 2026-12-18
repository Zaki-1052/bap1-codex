# investigations/contacts/code/plot_rna.py
"""RNA and sensitivity checks on the broad methylation associations."""
from plot_style import *

fig=plt.figure(figsize=(13.2,8.6))
heading(fig,'Much of the compartment association is shared with nuclear RNA changes',
        'Adult cerebellum   ·   Mutant minus control   ·   25 kb autosomal bins   ·   ΔPC1 > 0 indicates movement toward A')

def title(x,y,letter,text,sub):
    fig.text(x,y,letter,fontweight='bold',color=BLUE,fontsize=12)
    fig.text(x+.025,y,text,fontweight='bold',fontsize=11)
    fig.text(x,y-.027,sub,color=SECOND,fontsize=8.8)

def segment(ax,row,y,col,xmax,digits=3):
    lo,hi,v=row.p025,row.p975,row.delta_q2
    ax.plot([lo,hi],[y,y],color=col,alpha=.85,lw=1.6)
    ax.scatter(v,y,s=33,color=col,edgecolors='white',lw=.6,zorder=3)
    ax.text(xmax,y,number(v,digits),ha='right',va='center',color=col,fontsize=8.4)

title(.045,.839,'A','What does ΔPC1 add to prediction of Δ5hmC share?',
      'Each model starts with genomic context and other chromatin. All 87,797 bins enter.')
ax=fig.add_axes([.177,.555,.295,.224])
df=tab('rna_ablation_gains.tsv')
df=df[(df.outcome=='fraction')&(df.cohort=='all')&(df.model2==df.model1+'_PC')].set_index('model1')
keys=['base','base_level','base_local','base_gene','base_near','base_adult','base_allRNA']
names=['No RNA','Adult levels only','Local RNA','Gene RNA','Nearby RNA','All adult RNA','All RNA and ages']
ax.axvline(0,color=SECOND,ls=':',lw=.8)
for i,k in enumerate(keys): segment(ax,df.loc[k],6-i,PURPLE,.079)
ax.set_yticks(np.arange(7)[::-1],names);ax.set_ylim(-.6,6.6)
ax.set_xlim(-.002,.080);ax.set_xticks([0,.02,.04,.06])
ax.set_xlabel('Gain in held-out Q² from ΔPC1')
ax.tick_params(labelsize=8.7)

title(.537,.839,'B','More movement toward A at similar H2AK119ub gain',
      'Δ5hmCG difference, highest vs lowest fifth of ΔPC1 at high ΔH2AK119ub')
ax=fig.add_axes([.677,.555,.285,.224])
modes=['baseline','rna_level','rna','rna_markchanges']
s0=tab('balance_samples.tsv').rename(columns={'genotype':'condition'})
s1=tab('balance_RNA_samples.tsv');s1['contrast']=s1.high-s1.low
v=pd.concat([s0,s1],ignore_index=True).query('test=="P_within_U5" and outcome=="hmc"')
w=pd.concat([tab('balance_effects.tsv').rename(columns={'library_ci_low':'lo','library_ci_high':'hi'}),
             tab('balance_RNA_effects.tsv')],ignore_index=True).query('test=="P_within_U5" and outcome=="hmc"')
pairs=[]
ax.axvline(0,color=SECOND,ls=':',lw=.8)
for i,m in enumerate(modes):
    q=v.loc[v['mode']==m].pivot(index=['sex','batch'],columns='condition',values='contrast').reset_index()
    q['diff']=q.mut-q.ctrl
    pairs.append(q.assign(mode=m))
    row=w[w['mode']==m].iloc[0]
    np.testing.assert_allclose(q['diff'].mean(),row.contrast,atol=1.e-6)
    for j,x in enumerate(q.itertuples()):
        col=BLUE if x.batch==1 else RUST
        ax.scatter(x.diff,3-i+.18-j*.12,color=col,marker='o' if x.sex=='female' else '^',s=24,
                   edgecolors='white',lw=.45,zorder=4)
    ax.plot([row.contrast]*2,[3-i-.28,3-i+.28],lw=1,color=INK,zorder=2)
    ax.text(1.43,3-i,number(row.contrast),ha='right',va='center',color=INK,fontsize=9)
tsv(pd.concat(pairs,ignore_index=True),'rna_plot_paired.tsv')
ax.set_xlim(-.03,1.45);ax.set_xticks([0,.25,.5,.75,1.,1.25])
ax.set_yticks(np.arange(4)[::-1],['Starting state','+ RNA levels','+ RNA changes','+ Other mark changes'])
ax.tick_params(labelsize=8.6);ax.set_ylim(-.53,3.53)
ax.set_xlabel('Difference in mutant effect (percentage points)')
fig.text(.568,.479,'Adult evoC differences by sex (● female, ▲ male) and batch',color=SECOND,fontsize=8.3)
fig.text(.831,.479,'1',color=BLUE,fontsize=9.5,fontweight='bold')
fig.text(.842,.479,'or',color=SECOND,fontsize=8.3)
fig.text(.855,.479,'2',color=RUST,fontsize=9.5,fontweight='bold')
fig.text(.875,.479,'|  Mean',color=INK,fontsize=8.3)

title(.045,.411,'C','Do associations persist away from ATAC peaks?',
      'Masks remove CpGs in or within 2 kb of adult peaks. All models include RNA.')
ax=fig.add_axes([.178,.148,.294,.202])
r=tab('rna_adjust_gains.tsv')
ax.axvline(0,color=SECOND,ls=':',lw=.8)
for i,key in enumerate(['all','no_ATAC','no_ATAC_remeasure_U','unmeasured_gap']):
    q=r[r.cohort==key]
    a=q[(q.model1=='base_RNA')&(q.outcome=='fraction')].iloc[0]
    b=q[(q.model1=='base_RNA_P_noU')&(q.outcome=='total')].iloc[0]
    segment(ax,a,3-i+.146,PURPLE,.057)
    segment(ax,b,3-i-.146,GREEN,.057)
ax.set_xlim(-.002,.0585);ax.set_xticks([0,.01,.02,.03,.04])
ax.set_yticks(np.arange(4)[::-1],['All 87,797','Masked 87,788','Both masked¹ 83,730','No gene, no reads² 14,320'])
ax.set_ylim(-.47,3.47);ax.tick_params(labelsize=8.6)
ax.set_xlabel('Gain in held-out Q² from the specified predictor')

title(.537,.411,'D','Does limited RNA precision explain the remainder?',
      'Partial correlations with chromatin controls, using RNA within 25 kb and nearby')
ax=fig.add_axes([.677,.148,.285,.202])
precision=tab('rna_precision.tsv')
inds=[('none','before_RNA'),('spatial_level','measured'),('spatial','measured'),('spatial','cross_pair')]
for i,(design,level) in enumerate(inds):
    for key,col,off in [('PC1',PURPLE,.146),('ub',GREEN,-.146)]:
        q=precision[(precision.design==design)&(precision.RNA==level)&(precision.predictor==key)]
        m=q.loc[q.omit=='none','partial_r'].item()
        v=q.loc[q.omit.str.startswith('pair'),'partial_r']
        assert len(v)==7
        ax.plot([v.min(),v.max()],[3-i+off,3-i+off],lw=1.5,color=col)
        ax.scatter(m,3-i+off,s=33,color=col,edgecolors='white',lw=.6,zorder=4)
        ax.text(.43,3-i+off,number(m,3),ha='right',va='center',color=col,fontsize=8.5)
ax.axvline(0,color=SECOND,ls=':',lw=.8)
ax.set_xlim(-.006,.435);ax.set_xticks([0,.1,.2,.3]);ax.set_ylim(-.47,3.47)
ax.set_yticks(np.arange(4)[::-1],['No RNA','Levels only','Levels and changes','Precision adjustment³'])
ax.tick_params(labelsize=8.6);ax.set_xlabel('Partial Pearson correlation')
handles=[Line2D([0],[0],lw=1.5,marker='o',color=col,label=label) for col,label in [
    (PURPLE,'ΔPC1 with Δ5hmC share'),(GREEN,'ΔH2AK119ub rank with Δ(5mCG + 5hmCG)')]]
fig.legend(handles=handles,ncol=2,frameon=False,loc='lower center',bbox_to_anchor=(.5,.055),fontsize=9.2)
fig.text(.045,.038,'A and C show 95% chromosome bootstrap ranges. ¹ Also removed masked signal from ΔH2AK119ub. ² Unmasked bins without genes and with zero assigned RNA fragments.',fontsize=8.3,color=SECOND)
fig.text(.045,.018,'³ Cross-products between seven RNA pairs matched by age and sex estimate shared signal. D shows ranges after omitting one pair at a time. All adjustments are descriptive.',fontsize=8.3,color=SECOND)
save(fig,'rna_axes')
