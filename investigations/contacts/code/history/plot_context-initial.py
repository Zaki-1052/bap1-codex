# investigations/contacts/code/plot_context.py
"""Visual summary of the joint H3K36me2 and H2AK119ub context."""
from plot_style import *
fig=plt.figure(figsize=(13.3,9.0))
heading(fig,'H3K36me2 marks where a gain in H2AK119ub accompanies larger DNA changes',
        'Adult cerebellum   ·   Mutant minus control   ·   25 kb bins   ·   H3K36me2 ranks averaged over both genotypes',x=.045)
table=tab('k36_grid.tsv')
for i,(outcome,title,unit,limit,nd) in enumerate([
    ('adult_total_response','5mCG + 5hmCG','evoC percentage points',3.,2),
    ('all_CAC_diff','Protected CAC','Combined EM-seq percentage points',3.5,2),
    ('adult_gst_response','MeCP2-GST binding','Change in percentile rank',13.,1)]):
    ax=fig.add_axes([.08+.309*i,.525,.258,.306])
    x=table[(table.spec=='pooled')&(table.outcome==outcome)]
    mat=x.pivot(index='k',columns='u',values='mean').to_numpy()
    count=x.pivot(index='k',columns='u',values='count').to_numpy()
    panel(ax,'ABC'[i],title,f'{unit}   ·   {int(count.sum()):,} bins')
    im=ax.imshow(mat,aspect='auto',origin='lower',vmin=-limit,vmax=limit,cmap=RAMP)
    for r,c in np.ndindex(mat.shape):
        col='white' if abs(mat[r,c])>.57*limit else INK
        ax.text(c,r+.085,number(mat[r,c],nd),ha='center',va='center',color=col,fontsize=10.3,fontweight='bold')
        ax.text(c,r-.223,f'{int(count[r,c]):,}',ha='center',va='center',color=col,fontsize=7.6)
    for e in np.arange(.5,4,1):
        ax.axhline(e,color='white',lw=1.3);ax.axvline(e,color='white',lw=1.3)
    ax.set_xticks(range(5),range(1,6));ax.set_yticks(range(5),range(1,6))
    if i==0: ax.set_ylabel('H3K36me2 level\nquintile, low to high',labelpad=8)
    ax.set_xlabel('ΔH2AK119ub rank quintile, low to high')
    cax=fig.add_axes([.117+.309*i,.454,.188,.009])
    bar=fig.colorbar(im,cax=cax,orientation='horizontal',ticks=[-limit,0,limit])
    bar.outline.set_visible(False);bar.ax.tick_params(labelsize=7.8)
fig.text(.045,.404,'A–C show mean changes and numbers of bins. Color scales differ by assay. A high H3K36me2 rank can coincide with either sign of its genotype effect.',fontsize=8.9,color=SECOND)
fig.text(.045,.352,'D',fontsize=12,fontweight='bold',color=BLUE)
fig.text(.07,.352,'Compartment shift within the upper-right group',fontsize=11,fontweight='bold')
fig.text(.045,.33,'Adult evoC contrasts by sex and batch in 4,928 bins high on both axes',fontsize=8.7,color=SECOND)
ax=fig.add_axes([.095,.126,.354,.175])
v=tab('k36_three_samples.tsv.gz').query('k==5 and u==5 and outcome in ["total","mc","hmc"]')
z=v.pivot(index=['p','outcome','sex','batch'],columns='condition',values='level').reset_index()
z['change']=z.mut-z.ctrl
tsv(z,'k36_plot_paired.tsv')
ax.axhline(0,color='#93a4ae',lw=.8,ls=':')
mean=tab('k36_three.tsv').query('k==5 and u==5')
for t,(name,off) in enumerate([('mc',-.13),('hmc',0),('total',.13)]):
    a=z[z.outcome==name].sort_values(['p','sex','batch'])
    avg=a.groupby('p').change.mean()
    np.testing.assert_allclose(avg.to_numpy(),mean['adult_'+name+'_response'].to_numpy(),atol=1.e-6)
    ax.plot(np.arange(1,6)+off,avg,color=COLORS[name],lw=1.3)
    x=a.p.to_numpy()+off+np.tile([-.039,-.013,.013,.039],5)
    ax.scatter(x,a.change,edgecolors='white',lw=.45,color=COLORS[name],s=21,alpha=.9,zorder=4)
ax.set_xticks(range(1,6),[f'{i}\n({n:,})' for i,n in zip(range(1,6),mean.bins)])
ax.set_yticks([-2,0,2,4]);ax.set_ylabel('Change (percentage points)')
ax.set_xlabel('ΔPC1 quintile    (toward B  →  toward A)    ·    bins in parentheses',fontsize=8.6)
ax.set_xlim(.56,5.44);ax.set_ylim(-2.85,5.6);ax.tick_params(labelsize=8.5)
handles=[Line2D([0],[0],marker='o',color=COLORS[k],label=s) for k,s in [('mc','5mCG'),('hmc','5hmCG'),('total','5mCG + 5hmCG')]]
fig.legend(handles=handles,loc='lower left',bbox_to_anchor=(.106,.034),ncol=3,frameon=False,fontsize=8.5)

fig.text(.519,.352,'E',fontsize=12,fontweight='bold',color=BLUE)
fig.text(.544,.352,'Much of the interaction follows the starting state',fontsize=11,fontweight='bold')
fig.text(.519,.33,'High vs low ΔH2AK119ub contrast at high minus low H3K36me2, using thirds',fontsize=8.7,color=SECOND)
ax=fig.add_axes([.683,.126,.272,.175])
un=tab('k36_unadjusted.tsv').query('n_quantiles==3')
bal=tab('k36_balance_effects.tsv').query('n_quantiles==3 and mark=="pooled"')
ax.axvline(0,color=SECOND,lw=.8,ls=':')
for i,context in enumerate(['raw','sequence','history','changes','extended']):
    for tag,col,off in [('adult_total_response',INK,.155),('all_CAC_diff',GREEN,-.155)]:
        if context=='raw':
            m=un[un.outcome==tag].iloc[0]
            low,high,value=m.low,m.high,m.value
        else:
            m=bal[(bal.outcome==tag)&(bal.balance==context)].iloc[0]
            low,high,value=m.chrom_low,m.chrom_high,m.interaction
        y=4-i+off
        ax.plot([low,high],[y,y],color=col,lw=1.35)
        ax.scatter(value,y,color=col,s=27,edgecolors='white',lw=.5,zorder=3)
        ax.text(3.68,y,number(value),color=col,ha='right',va='center',fontsize=8.3)
ax.set_xlim(-.69,3.73);ax.set_ylim(-.53,4.52)
ax.set_yticks(np.arange(5)[::-1],['Unadjusted','Sequence, PC1, H2AK119ub','+ Chromatin, RNA, early CG','+ Measured changes','+ Quadratic terms'])
ax.tick_params(labelsize=8.3);ax.set_xticks([-.5,0,.5,1,1.5,2,2.5])
ax.set_xlabel('Difference in contrasts (percentage points)',fontsize=8.8)
handles=[Line2D([0],[0],marker='o',color=k,label=s) for k,s in [(INK,'5mCG + 5hmCG'),(GREEN,'Protected CAC')]]
fig.legend(handles=handles,loc='lower left',bbox_to_anchor=(.654,.037),ncol=2,frameon=False,fontsize=8.5)
fig.text(.045,.013,'D shows four matched pool contrasts per quintile. E shows 95% chromosome bootstrap ranges. Matching all four extreme fifths gave too little support for this comparison.',fontsize=8.45,color=SECOND)
save(fig,'k36_context')
