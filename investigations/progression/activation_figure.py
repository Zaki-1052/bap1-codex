# investigations/progression/activation_figure.py
"""Follow fixed young responders across healthy acetylation ranks, ages and DNA pools."""
from check_switch import *
from graphics import *
from matplotlib import patches
from matplotlib.ticker import PercentFormatter
from scipy.stats import t as student

LOW='#237263'
HIGH='#6b4591'
OTHER='#e4eaf0'
POINTS=[('mc','5mCG',MC),('hmc','5hmCG',HMC),('total','Classified sum',TOTAL)]


def measure():
    g=read(TAB/'switch_genes.tsv.gz').query('early_class').reset_index(drop=True)
    q=read(TAB/'switch_quintile_ids.tsv.gz').query("population=='P12_both'")
    g=g.merge(q[['id','group']],on='id',validate='one_to_one')
    assert len(g)==1221 and g['group'].nunique()==5
    t,m=inputs('genes')
    indices=pd.Index(t.id).get_indexer(g.id)
    assert indices.min()>=0
    mod=m[indices]
    z=np.concatenate([mod,mod.sum(axis=2,keepdims=True)],axis=2)
    estimates=[]
    samples=[]
    for k,u in g.groupby('group'):
        for j,(metric,_,_) in enumerate(POINTS):
            v=z[u.index,:,j].mean(axis=0)
            samples.append(META[['sample_id','stage','batch','condition','sex']].assign(metric=metric,group=k,percent=v))
            for l,stage in enumerate(AGE):
                est=pool_ci(v[l*8:l*8+8],stage)
                value=u[stage+'_'+metric+'_common'].mean()
                assert np.isclose(value,est['delta'],atol=1.e-6)
                estimates.append(dict(group=k,n=len(u),stage=stage,metric=metric,**est))
    d=pd.DataFrame(estimates)
    write(d,TAB/'quintile_effects.tsv',float_format='%.10g')
    write(pd.concat(samples),TAB/'quintile_libraries.tsv',float_format='%.10g')
    return d


def main():
    d=measure()
    s=read(TAB/'switch_quintiles.tsv.gz').query("population=='P12_both' and marker=='d14'").sort_values('group')
    assert list(s.n)==[245,244,244,244,244] and s.switch.sum()==238 and s.persist.sum()==439
    z=read(TAB/'second_study_effects.tsv').query("population=='early_calls' and age=='adult' and side=='difference'")
    sample=read(TAB/'second_study_libraries.tsv.gz').query("population=='early_calls' and stage=='adult' and reference=='P20'")
    fig,ax=plt.subplots(2,2,figsize=(12.2,9.0),gridspec_kw={'width_ratios':[1.08,1]})
    fig.subplots_adjust(left=.087,right=.976,bottom=.158,top=.825,wspace=.37,hspace=.61)
    fig.text(.025,.959,'Normal acetylation distinguishes two adult DNA responses',fontsize=16.5,fontweight='bold')
    fig.text(.025,.921,'1,221 gene bodies with lower 5mCG and higher 5hmCG in P12 mutants, grouped by H3K27ac in normal P20 granule neurons.',color=SOFT,fontsize=10.4)
    a=ax[0,0]
    panel(a,'A','What happens at the same genes in adults?')
    k=np.arange(1,6)
    early=s.persist/s.n
    reverse=s.switch/s.n
    other=1.-early-reverse
    a.bar(k,early,width=.77,color=LOW)
    a.bar(k,other,bottom=early,width=.77,color=OTHER)
    a.bar(k,reverse,bottom=1.-reverse,width=.77,color=HIGH)
    for i,j in enumerate(s.itertuples()):
        for count,pos in [(j.persist,early.iloc[i]/2),(j.switch,1-reverse.iloc[i]/2)]:
            if count>=18:
                a.text(i+1,pos,str(count),ha='center',va='center',fontsize=9,c='white',fontweight='bold')
            elif pos>.5:
                a.text(i+1,1.047,str(count),ha='center',va='center',fontsize=9,c=HIGH,fontweight='bold')
            else:
                a.text(i+1,.085,str(count),ha='center',va='center',fontsize=8.8,c=LOW,fontweight='bold')
        a.text(i+1,early.iloc[i]+other.iloc[i]/2,str(j.n-j.persist-j.switch),ha='center',va='center',fontsize=9,c=SOFT)
    a.set_ylabel('Adult calls within each fifth')
    a.set_ylim(0,1.096);a.yaxis.set_major_formatter(PercentFormatter(1))
    a.set_xticks(k,['Lowest\n245','2\n244','3\n244','4\n244','Highest\n244'])
    a.set_xlabel('P20 H3K27ac fifth and number of genes')
    fig.legend(handles=[patches.Patch(color=LOW,label='Same two directions'),patches.Patch(color=HIGH,label='Both directions reverse'),
                        patches.Patch(color=OTHER,label='Other or below threshold')],
               loc='upper left',bbox_to_anchor=(.017,.9),ncols=3,fontsize=9.5)
    a=ax[0,1]
    panel(a,'B','Changes without an adult significance cutoff')
    reference(a)
    zero(a)
    for j,(metric,name,col) in enumerate(POINTS):
        t=d.query("stage=='adult' and metric==@metric").sort_values('group')
        x=k+(j-1)*.12
        y=t.delta.to_numpy()
        a.errorbar(x,y,yerr=np.array([t.delta-t.lo,t.hi-t.delta]),lw=1.4,fmt='o-',ms=4.4,capsize=2,color=col,label=name)
    a.set_xticks(k,['Lowest','2','3','4','Highest'])
    a.set_xlabel('P20 H3K27ac fifth')
    a.set_ylabel('Adult mutant − control (points)')
    a.set_ylim(-2.05,1.9)
    a.legend(loc='upper left',ncols=3,bbox_to_anchor=(-.02,1.02),fontsize=8.8,columnspacing=1.1,handlelength=1.3)
    a=ax[1,0]
    panel(a,'C','Each adult DNA pool comparison')
    reference(a)
    zero(a)
    vals=[]
    for j,(metric,name,col) in enumerate(POINTS):
        subset=sample[sample.metric.eq(metric)].copy()
        p=subset.pivot(index=['batch','sex'],columns='condition',values='difference')
        x=p.mutant-p.control
        est=z.loc[(z.reference=='P20')&(z.metric==metric)].iloc[0]
        assert np.isclose(x.mean(),est.delta)
        a.plot(np.arange(4)+(j-1)*.15,x,'o',ms=6,color=col,mec='white',mew=.55)
        for idx,value in enumerate(x):vals.append(dict(metric=metric,batch=x.index[idx][0],sex=x.index[idx][1],contrast=value))
    write(pd.DataFrame(vals),TAB/'adult_quintile_pairs.tsv')
    a.set_xticks(np.arange(4),['F  ·  1','M  ·  1','F  ·  2','M  ·  2'])
    a.set_xlim(-.48,3.48);a.set_ylim(-3,3.4)
    a.set_xlabel('Sex and batch of each pair of libraries')
    a.set_ylabel('High − low genotype effects (points)')
    a=ax[1,1]
    panel(a,'D','Does a second reference give the same result?')
    keys=['P20','P20inner','P21ratio','P7ratio','P21input']
    a.axvline(0,color=SOFT,ls=(0,(3,3)),lw=.8)
    a.grid(axis='x',color=GRID,lw=.6);a.set_axisbelow(True)
    for j,(metric,name,col) in enumerate(POINTS[:2]):
        t=z.query('metric==@metric').set_index('reference').loc[keys]
        a.errorbar(t.delta,np.arange(len(keys))+(-.11 if j==0 else .11),
           xerr=np.array([t.delta-t.lo,t.hi-t.delta]),color=col,capsize=2,fmt='o',ms=4,lw=1.35)
    a.set_yticks(range(len(keys)),['P20 gene','P20 middle 60%','P21 gene / input','P7 gene / input','P21 input alone'])
    a.invert_yaxis()
    a.set_xlabel('Adult high − low genotype effects (points)')
    a.set_xlim(-2.9,3.25)
    fig.text(.025,.077,'A   Calls require q < 0.05 for both modifications in the lab analysis. B–D use all eligible gene estimates at common CpGs. Points denote percentage points.',fontsize=8.9,color=SOFT)
    fig.text(.025,.053,'B, D   Bars show 95% model intervals for four adult DNA pools per genotype. C compares the highest and lowest fifths from A within each sex and batch.',fontsize=8.9,color=SOFT)
    fig.text(.025,.029,'D   Each ranking uses the same 1,221 genes. P20 is from Zhao et al. P21 granule cells and P7 precursors are from Laas et al. The Bap1 samples are shared.',fontsize=8.9,color=SOFT)
    save(fig,HERE/'figures'/'acetylation_outcomes')

if __name__=='__main__':main()
