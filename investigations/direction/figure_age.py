# investigations/direction/figure_age.py
"""Disentangle age and chemistry at the same correctly oriented CpGs."""
from common import *
from graphics import *
HERE=Path(__file__).resolve().parent
TAB=HERE/'results'
POINTS={'favored':('Favored strand','#145679'),'other':('Opposite strand','#ad5729')}
SCORES={'T':('All modified CG',TOTAL),'H':('5hmCG',HMC),'T_minus_H':('WGBS − TAB',MC)}
DAYS=['W7','W79']


def load():
    d=read(TAB/'channels.tsv.gz')
    s=d[(d.support=='primary')&(d.class_name=='both')&d.group.eq('gain')&d.form.isin(SCORES)].copy()
    assert s.n_min.nunique()==1 and s.n_min.iloc[0]==104572 and s.n_max.iloc[0]==110615
    z=s.pivot(index=['position','sample'],columns='form',values='value')
    np.testing.assert_allclose(z['T']-z['H'],z['T_minus_H'],atol=1e-7)
    write(s,TAB/'figure_age_chemistry.tsv')
    return s.set_index(['position','sample','form'])


def levels(ax,d,mark,letter,title,lim,offset):
    panel(ax,letter,title)
    reference(ax)
    for key,side in zip(POINTS,[-1,1]):
        name,color=POINTS[key]
        v=[]
        for j,age in enumerate(DAYS):
            x=j+side*.045
            y=d.loc[(key,age,mark),'value']
            e=np.array([d.loc[(key,age+'_'+i,mark),'value'] for i in ['1','2']])
            np.testing.assert_allclose(e.mean(),y,atol=1e-8)
            v.append(y)
            ax.scatter(x+np.array([-.024,.024]),e,s=37,c=color,edgecolor='white',lw=.52,zorder=4)
            ax.hlines(y,x-.065,x+.065,color=color,lw=1.8,zorder=2)
            labelx=x+(.099 if j else -.099)
            ax.text(labelx,y+(offset if (j==1 and side==-1) else 0.),f'{y:.1f}',c=color,
                    va='center',ha='left' if j else 'right',fontsize=9.4,fontweight='bold')
        ax.plot(np.arange(2)+side*.045,v,color=color,lw=1.7)
    ax.set(xlim=(-.46,1.47),xticks=[0,1],xticklabels=['7 weeks','79 weeks'],
           ylabel='Mean across CpGs (%)',ylim=lim)
    line_legend(ax,list(POINTS.values()),columns=2,fontsize=8.5,loc='upper left')


def changed(ax,d):
    panel(ax,'D','Difference between strands')
    for j,(form,(_,color)) in enumerate(SCORES.items()):
        for k,age in enumerate(DAYS):
            sub=d.loc['gap',age,form]
            x=j+[-.133,.133][k]
            ax.plot([x,x],[0,sub.value],color=color,alpha=[1,.46][k],lw=11,solid_capstyle='butt')
            ax.vlines(x,sub.lo,sub.hi,color=INK,lw=1.3)
            ax.text(x,(sub.hi+.32 if sub.value>=0 else sub.lo-.32),f'{sub.value:+.1f}'.replace('-','−'),
                    c=color,ha='center',va='bottom' if sub.value>=0 else 'top',fontsize=9.0,fontweight='bold')
    zero(ax);reference(ax)
    ax.set(xticks=range(3),xticklabels=['WGBS','TAB','WGBS − TAB'],ylim=(-5.6,11.45),xlim=(-.5,2.5),
        ylabel='Favored − opposite (points)',yticks=[-4,-2,0,2,4,6,8,10])
    import matplotlib.patches as patches
    handles=[patches.Patch(color=INK,alpha=opacity,label=name) for name,opacity in [('7 weeks',1.),('79 weeks',.46)]]
    ax.legend(handles=handles,loc='upper right',ncols=2,fontsize=8.5,handlelength=1.45)


def main():
    d=load()
    fig,ax=plt.subplots(2,2,figsize=(11.6,8.05))
    fig.subplots_adjust(top=.84,bottom=.147,left=.083,right=.979,hspace=.48,wspace=.32)
    fig.text(.023,.975,'The less favored DNA strand gains more modification between 7 and 79 weeks',
             fontweight='bold',fontsize=14.9,va='top')
    fig.text(.023,.93,'Normal mouse cerebellum • Two males per age in He et al. • The biochemical DNMT3A and TET scores favor the same strand.',
             fontsize=10.1,color=SOFT,va='top')
    levels(ax[0,0],d,'T','A','All modified CG by WGBS',(54,75.6),.45)
    levels(ax[0,1],d,'H','B','5hmCG by TAB-seq',(13.,29.8),0.)
    levels(ax[1,0],d,'T_minus_H','C','5mCG estimated by WGBS minus TAB',(39.5,52.6),-.15)
    changed(ax[1,1],d)
    notes=['Each point in A–C is one mouse. Lines connect age-group means. D shows contrasts with chromosome omission intervals.',
           'All assays use the same 104,572–110,615 CpGs in regions of normal gain, selected in four splits of the separate lab DNA study.',
           'Per-site WGBS minus TAB values can be negative. We kept these values. Neither the difference nor its change with age measures a reaction rate.']
    for j,line in enumerate(notes):fig.text(.023,.079-.024*j,line,fontsize=8.7,color=SOFT,va='top')
    save(fig,HERE/'figures/chemistry_age')


if __name__=='__main__':main()
