# investigations/polycomb/code/plot_flat.py
"""Show the measurements defining four groups, their repeatability, and the direct contrasts."""
import numpy as np
import pandas as pd
from scipy import stats

from plot_joint import BLUE,AUB,GOLD,INK,QUIET,PALE,TAB,read,write,plt,save,simple,Line2D
from plot_timing import panel
from cross_outcomes import ORDER

TICKS=[0.,1.,2.6,3.6]
LABELS=['Lower K36','Upper K36','Lower K36','Upper K36']


def inputs():
    a=read(TAB/'flat_split_counts_effects.tsv')
    f=a.query("method=='split' and mode=='map30' and scale=='ratio'").set_index('contrast',verify_integrity=True)
    assert len(f)==3 and f.n_sites.eq(18384).all()
    s=read(TAB/'flat_split_counts_samples.tsv.gz').query("method=='split' and mode=='map30' and scale=='ratio'")
    for col,tag in [('low','lowU'),('high','highU')]:
        np.testing.assert_allclose(s[col],np.log2(s[tag+'_highK']/s[tag+'_lowK']),atol=1.e-8)
    np.testing.assert_allclose(s.difference,s.high-s.low,atol=1.e-8)
    paired=[]
    for age,k in [('P12','early'),('adult','adult')]:
        sample=s[s.stage.eq(age)].sort_values(['condition','rep'])
        assert sample.condition.tolist()==['ctrl']*4+['mut']*4 and sample.rep.tolist()==[1,2,3,4]*2
        for col,contrast in [('low','lower_ub'),('high','higher_ub'),('difference','interaction')]:
            ctrl,mut=np.split(sample[col].to_numpy(),2)
            y=mut-ctrl
            bounds=stats.t.interval(.95,3,loc=y.mean(),scale=stats.sem(y))
            np.testing.assert_allclose([y.mean(),*bounds],f.loc[contrast,[k,k+'_low',k+'_high']].astype(float),atol=1.e-8)
            for i,delta in enumerate(y):
                paired.append(dict(age=age,contrast=contrast,rep=i+1,value=delta))
    weights=read(TAB/'flat_split_counts_exposure.tsv').set_index('variable')
    held=read(TAB/'flat_split_counts_held.tsv').pivot(index='held_pair',columns='group',values='meanlog')[ORDER]
    assert held.shape==(6,4) and held.notna().all().all()
    np.testing.assert_allclose(held.mean(),weights.loc['checked',ORDER].astype(float),atol=1.e-8)
    subsets=pd.concat([read(TAB/f'flat_{i}_means.tsv.gz') for i in range(8)],ignore_index=True)
    support=pd.concat([read(TAB/f'flat_{i}_support.tsv') for i in range(8)],ignore_index=True)
    assert not support.duplicated(['fold','partition']).any()
    checks=subsets[subsets.variable.eq('validation')].copy()
    assert len(checks)==len(support)
    # Each point summarizes one choice of assignment, baseline and validation
    # pairs. The displayed range does not estimate independent-sample uncertainty.
    checked=checks.groupby('partition')[ORDER].mean()
    assert len(checked)>0
    np.testing.assert_allclose(checks.groupby('fold')[ORDER].mean().mean(),
                               weights.loc['validation',ORDER].astype(float),atol=1.e-8)
    pooled=read(TAB/'flat_all_counts_effects.tsv')
    first=read(TAB/'cross_direct.tsv')
    comparisons=[]
    for description,df,fit,mode in [
         ('Split H3K36me2',a,'split','map30'),('Unique endpoints',a,'split','unique'),
         ('1,001 bp windows',a,'split','map30_near'),('All K36 pairs',pooled,'matched','map30'),
         ('Narrower small change',pooled,'narrow','map30'),
         ('H2AK119ub summits',first,'split','map30')]:
        eligible=df[(df.scale=='ratio')&(df['mode']==mode)&df.contrast.eq('interaction')]
        if df is first:
            q=eligible[eligible.fit.eq('matched')&eligible.definition.eq(fit)&eligible.panel.eq('primary')]
        else:
            q=eligible[eligible.method.eq(fit)]
        assert len(q)==1,(description,q.shape)
        z=q.iloc[0]
        comparisons.append(dict(description=description,estimate=z.adult,low=z.adult_low,high=z.adult_high,
                         chromosome_low=z.adult_chr_low,chromosome_high=z.adult_chr_high))
    comparisons=pd.DataFrame(comparisons)
    sample_pairs=pd.DataFrame(paired)
    write(sample_pairs,TAB/'flat_figure_age_pairs.tsv')
    write(checked.reset_index(),TAB/'flat_figure_k36_partitions.tsv')
    write(comparisons,TAB/'flat_figure_checks.tsv')
    print('direct paired contrasts',sample_pairs.groupby(['age','contrast']).value.mean(),flush=True)
    print('support',len(support),'min ess',support.minimum_ess.min(),'min/max flat counts',
          support.flat.min(),support.flat.max(),'min/max gains',support.gain.min(),support.gain.max(),flush=True)
    print(comparisons.round(4).to_string(index=False),flush=True)
    return f,sample_pairs,weights,held,checked,comparisons,support


def exposure_panel(ax,chosen,checked,y,marker):
    simple(ax)
    ax.axhline(0,color=QUIET,linewidth=.7)
    ax.axvline(1.80,color=PALE,linewidth=1)
    span=np.max(np.abs(y))
    n=len(y)
    for j,k in enumerate(ORDER):
        color=BLUE if j<2 else AUB
        pos=TICKS[j]
        ax.scatter(pos+np.linspace(-.15,.15,n),y[:,j],s=17 if n<10 else 7,color=color,linewidth=0,
                   alpha=.56 if n<10 else .35,zorder=3)
        ax.plot(pos+.25,checked[j],marker='o',ms=6.5,mec='white',mew=.6,color=color,zorder=4)
        ax.plot(pos-.25,chosen[j],marker='x',ms=6,mew=1.4,color=INK,zorder=4)
    q=np.r_[0,chosen,checked,y.ravel()]
    a,b=q.min(),q.max()
    ax.set_ylim(a-.08*(b-a),b+.09*(b-a))
    ax.set_xlim(-.55,4.15)
    ax.set_xticks(TICKS,LABELS,fontsize=9)
    ax.set_ylabel(marker+' change\nΔ log₂(1 + signal)',labelpad=6)
    ax.text(.50,-.19,'Small H2AK119ub change',ha='center',va='top',transform=ax.get_xaxis_transform(),color=BLUE,fontsize=9.6)
    ax.text(3.10,-.19,'H2AK119ub gain',ha='center',va='top',transform=ax.get_xaxis_transform(),color=AUB,fontsize=9.6)


def outcome_panel(ax,t,points):
    simple(ax)
    ax.axhline(0,color=QUIET,lw=.7)
    ax.axvline(1.8,color=PALE,lw=1)
    vals=[]
    for i,(age,k) in enumerate([('P12','early'),('adult','adult')]):
        q=points[points.age.eq(age)].pivot(index='rep',columns='contrast',values='value')
        x=TICKS[2*i:2*i+2]
        for j,(_,row) in enumerate(q.iterrows()):
            pos=np.asarray(x)+np.linspace(-.145,.145,4)[j]
            y=row[['lower_ub','higher_ub']].to_numpy()
            ax.plot(pos,y,lw=.7,color='#9eacb6',alpha=.85)
            ax.scatter(pos,y,c=[BLUE,AUB],s=22,linewidth=.4,edgecolor='white',zorder=3)
            vals.extend(y)
        for pos,name,color in zip(x,['lower_ub','higher_ub'],[BLUE,AUB]):
            a=t.at[name,k];lo=t.at[name,k+'_low'];hi=t.at[name,k+'_high']
            ax.errorbar(pos+.32,a,yerr=[[a-lo],[hi-a]],fmt='s',color=color,ms=6,capthick=1.1,
                        elinewidth=1.3,capsize=3,zorder=4)
            vals.extend([lo,hi])
        ax.text(np.mean(x)+.1,-.20,'P12' if i==0 else 'Adult',transform=ax.get_xaxis_transform(),
                color=INK,weight='bold',ha='center',va='top',fontsize=10)
    a,b=min(vals+[0]),max(vals+[0])
    ax.set_xlim(-.48,4.20)
    ax.set_ylim(a-.09*(b-a),b+.10*(b-a))
    ax.set_ylabel('H3K27me3 genotype effect\non log₂(upper / lower K36 group)',labelpad=6)
    ax.set_xticks(TICKS,['Small','Gain','Small','Gain'],fontsize=9)


def sensitivity(ax,x):
    ax.set_axisbelow(True)
    ax.grid(axis='x',color=PALE,linewidth=.7)
    ax.axvline(0,color=QUIET,linewidth=.7)
    y=np.arange(len(x))[::-1]
    e=x.estimate.to_numpy()
    for pos,col,name,tag,marker in [(.13,BLUE,'Libraries','','o'),(-.13,GOLD,'Chromosomes','chromosome_','s')]:
        lo=x[tag+'low'].to_numpy();hi=x[tag+'high'].to_numpy()
        for i,val in enumerate(e):
            ax.plot([lo[i],hi[i]],[y[i]+pos]*2,color=col,lw=1.55)
        ax.scatter(e,y+pos,marker=marker,c=col,s=22,zorder=3,label=name)
    labels=[a+'   '+f'{t:+.2f}'.replace('-','−') for a,t in zip(x.description,e)]
    ax.set_yticks(y,labels,fontsize=8.7)
    ax.set_ylim(-.55,len(x)-.45)
    ax.tick_params(axis='y',length=0,pad=8)
    ax.spines['left'].set_visible(False)
    ax.set_xlabel('Gain minus comparison group (log₂)',labelpad=5)
    ax.legend(ncol=2,loc='upper center',bbox_to_anchor=(.48,-.25),frameon=False,fontsize=9)


def main():
    t,points,e,u,k,s,usable=inputs()
    fig=plt.figure(figsize=(14.0,10.0))
    fig.text(.049,.969,'H3K27me3 responses at small and large H2AK119ub changes',weight='bold',fontsize=18,va='top')
    fig.text(.049,.927,'18,384 active H3K27ac summit candidates   |   4,001 bp intervals   |   Mutant minus control in cerebellum',
             color=QUIET,fontsize=10.7,va='top')
    panel(fig,.049,.868,'A','H2AK119ub in separate library sets','Six held library pairs, averaged over each pair’s four validation sets')
    panel(fig,.545,.868,'B','H3K36me2 response in the same site groups','36 partitions of the same six pairs into selection, baseline and validation')
    keys=[Line2D([],[],color=INK,marker='x',lw=0,ms=6,label='Selection mean'),
          Line2D([],[],color=QUIET,marker='o',lw=0,ms=6,label='Held mean')]
    fig.legend(handles=keys,loc='upper right',bbox_to_anchor=(.966,.939),frameon=False,ncol=2,fontsize=9.5)
    exposure_panel(fig.add_axes([.116,.565,.336,.216]),e.loc['ub_d',ORDER].to_numpy(float),
                  e.loc['checked',ORDER].to_numpy(float),u.to_numpy(),'H2AK119ub')
    exposure_panel(fig.add_axes([.614,.565,.336,.216]),e.loc['score',ORDER].to_numpy(float),
                  e.loc['validation',ORDER].to_numpy(float),k.to_numpy(),'H3K36me2')
    panel(fig,.049,.452,'C','H3K27me3 separation by H3K36me2 response','Four collection strata at each age and their mean with 95% t interval')
    panel(fig,.545,.452,'D','Difference in adult H3K27me3 separation','95% intervals use libraries and chromosomes separately')
    outcome_panel(fig.add_axes([.116,.156,.336,.213]),t,points)
    sensitivity(fig.add_axes([.704,.156,.246,.213]),s)
    fig.text(.049,.044,'Small changes are within ±0.05 and gains are ≥0.20 in Δ log₂(1 + H2AK119ub signal). Upper and lower refer to H3K36me2 change quarters.',
             color=QUIET,fontsize=9.5)
    fig.text(.049,.019,'The last row uses called H2AK119ub gains and sites without a call. The chromosome intervals keep the measured libraries and fitted weights fixed.',
             color=QUIET,fontsize=9.5)
    save(fig,'flat')


if __name__=='__main__':
    main()
