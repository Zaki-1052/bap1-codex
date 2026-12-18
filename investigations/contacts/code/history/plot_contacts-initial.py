# investigations/contacts/code/plot_contacts.py
"""Compare regional response sharing with prediction of promoter-linked RNA."""
from plot_style import *
fig=plt.figure(figsize=(13.4,8.7))
heading(fig,'Contact partners share a regional DNA response to Bap1 loss',
        'P13 control Hi-C   ·   Adult DNA changes at equidistant partners 100 kb to 2 Mb away   ·   Adult RNA from 14 nuclear libraries',x=.045)

def title(x,y,letter,text,sub):
    fig.text(x,y,letter,fontweight='bold',color=BLUE,fontsize=12)
    fig.text(x+.025,y,text,fontweight='bold',fontsize=11)
    fig.text(x,y-.029,sub,color=SECOND,fontsize=8.7)

def effect(ax,tick,v,lo,hi,col):
    ax.plot([lo,hi],[tick,tick],lw=1.6,color=col)
    ax.scatter(v,tick,color=col,edgecolors='white',lw=.55,s=32,zorder=4)

title(.045,.845,'A','Which partner has the closer DNA response?',
     '2,601,998 equidistant comparisons at 84,721 focal bins with ≥2-fold preference')
ax=fig.add_axes([.17,.546,.29,.232])
data=tab('choice_P13_ice_ctrl.tsv')
cases=['twofold','twofold_100_200','twofold_225_500','twofold_525_1000','twofold_1025_2000','twofold_similar_baseline','opposite_half_control']
tags=['All distances','100–200 kb','225–500 kb','525 kb–1 Mb','1.025–2 Mb','Similar control PC1','Shifted contacts¹']
for j,(score,col,off) in enumerate([('fraction',PURPLE,.137),('total',GREEN,-.137)]):
    q=data[data.outcome.eq(score)].set_index('subset')
    for i,key in enumerate(cases):
        row=q.loc[key]
        t=6-i+off
        effect(ax,t,100*row.win_fraction,100*row.win_low,100*row.win_high,col)
        ax.text(62.1,t,f'{row.win_fraction*100:.1f}%',color=col,fontsize=8.1,va='center',ha='right')
ax.axvline(50,color=SECOND,lw=.85,ls=':')
ax.set_yticks(np.arange(7)[::-1],tags)
ax.set_xticks([50,52,54,56,58,60]);ax.set_ylim(-.55,6.55);ax.set_xlim(49.2,62.4)
ax.set_xlabel('More frequent partner is closer (%)')
ax.tick_params(labelsize=8.7)
title(.526,.845,'B','The association weakens after adjustment',
      'Same comparisons as A, using covariance between adult evoC batches')
ax=fig.add_axes([.683,.546,.259,.232])
cases=['unadjusted','early_state','RNA','chromatin','chromatin_RNA','all','sex_interaction']
tags=['Unadjusted','Early chromatin state','RNA','Chromatin','Chromatin and RNA','Also early CG, PC1, marks','Sex interaction²']
data=tab('partner_covariance.tsv')
for score,col,off in [('fraction',PURPLE,.137),('total',GREEN,-.137)]:
    q=data[data.subset.eq('twofold')&data.outcome.eq(score)].set_index('adjustment')
    for i,key in enumerate(cases):
        row=q.loc[key]
        t=6-i+off
        effect(ax,t,row.scaled_gain,row.gain_low,row.gain_high,col)
        ax.text(.312,t,number(row.scaled_gain,3),color=col,fontsize=8.1,va='center',ha='right')
ax.axvline(0,color=SECOND,lw=.8,ls=':')
ax.set_yticks(np.arange(7)[::-1],tags);ax.set_xlim(-.01,.316);ax.set_ylim(-.55,6.55)
ax.set_xticks([0,.05,.1,.15,.2,.25]);ax.tick_params(labelsize=8.7)
ax.set_xlabel('Excess covariance, scaled by pooled variability')
handles=[Line2D([0],[0],marker='o',color=c,label=k) for c,k in [(PURPLE,'Change in 5hmC share'),(GREEN,'Change in 5mCG + 5hmCG')]]
fig.legend(handles=handles,ncol=2,frameon=False,loc='center',bbox_to_anchor=(.5,.457),fontsize=9.3)

title(.045,.39,'C','Measured contacts add little to RNA prediction',
     'Each row adds features to a model with local chromatin and nearby activity')
ax=fig.add_axes([.19,.143,.273,.179])
for off,phase,col in [(+.134,'full',BLUE),(-.134,'reserved',RUST)]:
    m=tab('improvement_main_'+phase+'_ridge.tsv')
    sub=tab('orientation_split_gain.tsv').query('phase==@phase')
    for i,(table,x,y) in enumerate([(m,'linear','preference'),(m,'linear','remodeling'),(m,'linear','both'),
                                   (sub,'base','split'),(m,'linear','body')]):
        row=table[(table.model1==x)&(table.model2==y)].iloc[0]
        t=4-i+off
        effect(ax,t,row.delta_q2,row.p025,row.p975,col)
        ax.text(.148,t,number(row.delta_q2,4),color=col,fontsize=8.1,va='center',ha='right')
ax.axvline(0,color=SECOND,lw=.8,ls=':')
ax.set_xlim(-.009,.152);ax.set_ylim(-.53,4.53)
ax.set_yticks(np.arange(5)[::-1],['Contact preference','Contact change','Both contact terms','Inside vs outside gene','Gene-body chromatin'])
ax.tick_params(labelsize=8.35);ax.set_xticks([0,.025,.05,.075,.10]);ax.set_xlabel('Gain in held-out Q²')
handles=[Line2D([0],[0],marker='o',color=c,label=k) for c,k in [(BLUE,'All 19 chromosomes'),(RUST,'Five reserved chromosomes')]]
fig.legend(handles=handles,ncol=2,loc='lower center',bbox_to_anchor=(.267,.058),frameon=False,fontsize=8.5)

title(.526,.39,'D','Gene-body contact preference tracks local RNA',
      'Adult Hi-C at 1,031 genes after excluding candidate centers at both partners')
ax=fig.add_axes([.62,.143,.308,.179])
x=tab('orientation_by_sample.tsv').query('scheme=="ice" and width==3 and definition=="quiet"')
for k,off,col in [('ctrl',-.145,BLUE),('mut',.145,RUST)]:
    q=x[x['sample'].str.startswith(k)]
    for i,s in q.groupby('quintile'):
        p=i+off
        ax.scatter(p+np.linspace(-.055,.055,3),s.log_ratio,color=col,edgecolors='white',lw=.5,s=29,zorder=4)
        ax.plot([p-.12,p+.12],[s.log_ratio.mean()]*2,color=INK,lw=.95)
ax.set_xticks(np.arange(1,6),[f'{i} ({n})' for i,n in zip(range(1,6),x.groupby('quintile').n.first())])
ax.set_xlabel('Adult RNA change quintile, low to high (genes)')
ax.set_ylabel('Mean log₂ contact ratio\ngene body / upstream')
ax.set_yticks([.4,.45,.5,.55,.6]);ax.set_ylim(.394,.61);ax.tick_params(labelsize=8.45)
handles=[Line2D([0],[0],marker='o',ls='none',color=c,label=k) for c,k in [(BLUE,'Control library'),(RUST,'Mutant library')]]
fig.legend(handles=handles,ncol=2,loc='lower center',bbox_to_anchor=(.769,.058),frameon=False,fontsize=8.5)
fig.text(.045,.041,'A–C show 95% chromosome bootstrap ranges. A averages over distances per focal bin, with ties split. B uses each batch once as focal and once as partner.',fontsize=8.65,color=SECOND)
fig.text(.045,.018,'¹ Contact direction comes from a half-chromosome translation. ² The genotype contrast reverses sign in males. C uses 10,324 genes, including 2,841 on the five reserved chromosomes.',fontsize=8.4,color=SECOND)
save(fig,'physical_partners')
