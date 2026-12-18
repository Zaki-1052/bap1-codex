# investigations/acquisition/plot_age.py
"""Show the global trend and matched endpoints distinctly, with every measured pool visible."""
from tiles import *
from graphics import *

AGE0='#7a8892'
LOSS='#824e93'
GAIN='#136f6a'


def table():
    d=read(TAB/'calibrated_splits.tsv').query("model=='quadratic' and match=='fine' and arm in ['loss','gain']")
    cols=['mc','hmc','total']
    rows=[]
    for r in d.itertuples():
        for stage,id0 in [('P12',r.test_early),('adult',r.test_adult)]:
            for genotype,j in [('ctrl',id0),('mut',id0+4)]:
                sample=BIO.iloc[j]
                assert sample.stage==stage and sample.condition=={"ctrl":"control","mut":"mutant"}[genotype]
                rows.append(dict(stage=stage,genotype=genotype,sample=sample.sample_id,sex=sample.sex,batch=sample.batch,
                    arm=r.arm,**{k:getattr(r,k+'_'+stage+'_'+genotype) for k in cols}))
    t=pd.DataFrame(rows)
    idx=['stage','genotype','sample','sex','batch','arm']
    assert t.groupby(idx).size().eq(2).all()
    out=t.groupby(idx,as_index=False)[cols].mean()
    assert len(out)==32
    write(out,TAB/'age_figure_pools.tsv',float_format='%.11g')
    s=read(TAB/'calibrated.tsv').query("model=='quadratic' and match=='fine'")
    for (age,g,arm),v in out.groupby(['stage','genotype','arm']):
        assert len(v)==4
        field='total_'+age+'_'+g
        z=s.query('arm==@arm and measure==@field').value.item()
        np.testing.assert_allclose(z,v.total.mean(),atol=1e-7)
    return out


def trajectory(ax,points,arm,title,label):
    x=points[points.arm.eq(arm)]
    panel(ax,label,title)
    for g,color,shift in [('ctrl',WT,-.052),('mut',KO,.052)]:
        y=[]
        for j,age in enumerate(['P12','adult']):
            obs=x[(x.genotype==g)&(x.stage==age)].sort_values('sample')
            value=obs.total.to_numpy()
            m=value.mean()
            y.append(m)
            ax.scatter(j+shift+np.linspace(-.035,.035,len(value)),value,s=32,c=color,edgecolor='white',
                       zorder=4,lw=.54)
            ax.plot([j+shift-.047,j+shift+.047],[m,m],color=color,lw=1.8,zorder=3)
            if j==1 or g=='ctrl':
                dx=.118 if j else -.13
                dy=0 if not j else (-2.0 if g=='ctrl' else 2.0)
                ax.text(j+dx,m+dy,f'{m:.1f}',ha='left' if j else 'right',va='center',color=color,
                        fontweight='bold',fontsize=9.5)
        ax.plot(np.array([0.,1.])+shift,y,c=color,lw=1.9,zorder=2)
    ax.set(xticks=[0,1],xticklabels=['P12','Adult'],xlim=(-.34,1.39),ylim=(15,82),yticks=[20,30,40,50,60,70,80])
    ax.set_ylabel('Modified CG (%)')
    reference(ax)
    line_legend(ax,[('Control',WT),('Bap1 mutant',KO)],loc='lower left' if arm=='loss' else 'upper left',columns=2)


def curves(ax):
    d=read(TAB/'trajectory.tsv.gz').query("panel=='range' and unit=='tiles' and other.isna()")
    x=d[d.measure=='total_normal'].set_index('group').value.sort_values()
    assert len(x)==14
    panel(ax,'C','How the response varies across the genome')
    for k,c in [('total_P12',AGE0),('total_adult',KO)]:
        y=d[d.measure.eq(k)].set_index('group').loc[x.index]
        ax.plot(x,y.value,'o-',color=c,lw=1.6,ms=4.1,zorder=3)
        ax.vlines(x,y.lo,y.hi,color=c,lw=1.0,zorder=4)
    ax.axvline(0,color=GRID,lw=.8)
    zero(ax)
    ax.set_xlabel('Age change in held-out controls (percentage points)')
    ax.set_ylabel('Mutant − control (points)')
    ax.set(xticks=[-50,-25,0,25,50],ylim=(-4,11.3),xlim=(-52,52),yticks=[-3,0,3,6,9])
    line_legend(ax,[('Adult',KO),('P12',AGE0)],columns=1,loc='upper right')


def differences(ax,pts):
    panel(ax,'D','Adult responses after matching control levels')
    p=pts[pts.stage.eq('adult')].set_index(['arm','genotype','sex','batch'])
    s0=read(TAB/'calibrated.tsv').query("model=='quadratic' and match=='fine'")
    rows=[]
    for group,c,dx in [('gain',GAIN,-.15),('loss',LOSS,.15)]:
        v=p.loc[group]
        for i,m in enumerate(['total','mc','hmc']):
            obs=v.loc['mut',m]-v.loc['ctrl',m]
            x=i+dx
            shown=obs.sort_index().to_numpy()
            field=m+'_adult'
            estimate=s0.query('arm==@group and measure==@field').value.item()
            np.testing.assert_allclose(shown.mean(),estimate,atol=1.e-7)
            groups_with_mean(ax,x,shown,c,jit=.069,size=33)
            y=shown.max()+.57 if estimate>=0 else shown.min()-.45
            ax.text(x,y,f'{estimate:+.1f}',ha='center',va='bottom' if estimate>=0 else 'top',fontsize=9.5,color=c,fontweight='bold')
            rows.append(dict(group=group,mark=m,value=estimate,**dict((f'{sex}{batch}',y) for (sex,batch),y in obs.items())))
    write(pd.DataFrame(rows),TAB/'age_figure_effects.tsv',float_format='%.11g')
    zero(ax)
    reference(ax)
    ax.set(ylabel='Mutant − control (points)',xticks=[0,1,2],xticklabels=['Total','5mCG','5hmCG'],
           ylim=(-4.1,13.0),xlim=(-.5,2.5),yticks=[-3,0,3,6,9])
    points_legend(ax,[('Normal gain',GAIN),('Normal loss',LOSS)],loc='upper center',columns=2)


def main():
    pts=table()
    fig,axs=plt.subplots(2,2,figsize=(11.4,8.15),gridspec_kw={'hspace':.48,'wspace':.30})
    fig.subplots_adjust(left=.082,right=.98,bottom=.15,top=.855)
    fig.text(.024,.978,'Similar adult DNA levels can conceal different responses to Bap1 loss',
             fontweight='bold',fontsize=15,va='top',color=INK)
    fig.text(.024,.937,'Cerebellar nuclei   •   500 bp windows   •   Normal direction was defined in separate control pools.',
             fontsize=10.3,va='top',color=SOFT)
    trajectory(axs[0,0],pts,'gain','Normal gain to about 49% modified CG','A')
    trajectory(axs[0,1],pts,'loss','Normal loss to about 49% modified CG','B')
    curves(axs[1,0])
    differences(axs[1,1],pts)
    fig.text(.024,.058,'A, B and D use 14,213–17,207 gain and 7,849–8,517 loss windows, weighted to match adult DNA and the size of the age change.\n'
             'Points show four pools per genotype and age, or their four same-sex, same-batch differences in D. Each pool contains three mice.\n'
             'C groups all 1,486,012 eligible windows by normal age change. Bars show 95% intervals across chromosome omissions, holding pools fixed.',
             fontsize=8.9,va='top',color=SOFT,linespacing=1.45)
    save(fig,BASE/'figures/age_response')


if __name__=='__main__':main()
