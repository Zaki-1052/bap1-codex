# investigations/state_mixture/code/figures.py
"""Individual biological libraries and external profile checks for the two main questions."""
from common import *
from graphics import INK,SOFT,GRID,WT,KO,HMC,MC,panel
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FuncFormatter
from effects import stat

PAIRS=[('R_gain','R_below'),('G_both','G_neither'),('L_acloss','L_rest')]
SHORT=['P12-only low modified CG','Normal rise in modified CG','Normal fall in modified CG']
DETAIL=['RING1B gain / below cutoff','H3K4me3 + RING1B / neither','H3K27ac loss / rest']
ARM={'F':(HMC,'o',.105),'M':(MC,'s',-.105)}
NORMAL='#d4e0ed'
YCOL={'F':'F selects, M checks','M':'M selects, F checks'}


def colour(h,e='none'):
    return Line2D([0],[0],marker='o',ls='none',markersize=6.2,mfc=h,mec=e)


def marks():
    return [Line2D([0],[0],marker=m,ls='none',markersize=5.5,mfc=c,mec='white',
             markeredgewidth=.4,label=YCOL[s]) for s,(c,m,_) in ARM.items()]


def legend(ax,handles,columns=2,offset=-.22):
    ax.legend(handles=handles,loc='upper center',bbox_to_anchor=(.50,offset),
              ncols=columns,fontsize=8.4,handletextpad=.45,columnspacing=1.1,handlelength=1.1,
              borderaxespad=0.)


def sample_legend(ax,offset):
    handles=[]
    for name,c in [('Control',WT),('Mutant',KO)]:
        h=colour(c)
        h.set_label(name)
        handles.append(h)
    for name,style in [('March','o'),('July','D')]:
        handles.append(Line2D([0],[0],label=name,ls='none',marker=style,
                              mec=SOFT,mfc=SOFT if style=='o' else 'white',ms=5.2))
    legend(ax,handles,4,offset)


def grid(ax,where,labels,extent,ticks):
    ax.set_yticks(where,labels)
    ax.set_xlim(*extent)
    ax.set_xticks(ticks)
    ax.tick_params(axis='y',length=0,pad=7)
    ax.spines[['left','right','top']].set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(axis='x',color=GRID,lw=.6)
    ax.axvline(0,color=SOFT,lw=.85,ls=(0,(3,3)),zorder=1)


def dot(ax,y,val,lo,hi,c,m='o',size=5.5):
    ax.plot([lo,hi],[y,y],lw=1.65,color=c,solid_capstyle='round',zorder=3)
    ax.plot(val,y,marker=m,ls='none',ms=size,mec='white',mew=.55,mfc=c,zorder=5)


def sample_points(ax,y,v,center=True):
    v=np.asarray(v,float)
    offset=v[~BULK].mean() if center else 0.
    vals=v-offset
    for direction,c in [(False,WT),(True,KO)]:
        d=.20 if direction else -.20
        for group,shape in enumerate(['o','D']):
            q=vals[(BATCH==group)&(BULK==direction)]
            ax.scatter(q,y+d+(group-.5)*.235+np.linspace(-.079,.079,3),
               marker=shape,s=21 if group==0 else 15,facecolors=c if group==0 else 'white',
               edgecolors='white' if group==0 else c,linewidths=.8 if group==0 else 1.05,zorder=4)
        ax.vlines(vals[BULK==direction].mean(),y+d-.21,y+d+.21,lw=1.5,color=c,zorder=2)
    return offset


def save_figure(fig,stem):
    for form in ['pdf','png']:
        fig.savefig(F/f'{stem}.{form}',dpi=175,bbox_inches='tight',pad_inches=.12)
    plt.close(fig)


def targets():
    fig=plt.figure(figsize=(13.4,8.4))
    area=fig.add_gridspec(2,2,left=.18,right=.971,bottom=.135,top=.87,
                          height_ratios=[1.,1.03],wspace=.60,hspace=.63)
    a,b,c,d=[fig.add_subplot(q) for q in area]
    fig.suptitle('Adult ATAC changes at sites defined by control DNA and histone assays',
                 x=.04,y=.994,ha='left',fontsize=15.8,fontweight='bold')
    fig.text(.04,.944,'Adult ATAC used six male libraries per genotype. F and M denote the female and male atlas series. Intervals in B and C use library variation.',color=SOFT,fontsize=9.7)
    count=readtab(OUT/'libraries.tsv.gz').query("assay=='end'").set_index('panel_id')
    target=readtab(OUT/'contrasts.tsv.gz',dtype={'split':str}).query(
            "mode=='main' and split=='11' and assay=='end'").set_index('name')
    matched=readtab(OUT/'match_reference.tsv.gz').query(
            "assay=='end' and classes=='states' and context=='reference' and train!='both'")
    original=[]
    effects=[]
    ylabels=[]
    for j,(u,v) in enumerate(PAIRS):
        row=target.loc[u+'__'+v]
        y=2-j
        p=count.loc[row.a,NAMES].to_numpy(float)/row.n1
        q=count.loc[row.b,NAMES].to_numpy(float)/row.n2
        ratio=np.log2(p/q)
        np.testing.assert_allclose(stat(ratio)['effect'],row.effect,atol=1e-9)
        off=sample_points(a,y,ratio)
        np.testing.assert_allclose(off,row.ctrl_mean,atol=1e-9)
        ylabels.append(f'{SHORT[j]}\n{DETAIL[j]}\n{row.n1:,} / {row.n2:,} elements')
        for k,lib in enumerate(NAMES):
            original.append(dict(group=u,comparison=v,sample=lib,ctrl_mean=off,
                          log_ratio=ratio[k],centered=ratio[k]-off,num_mean=p[k],den_mean=q[k]))
        for arm,(col,sym,shift) in ARM.items():
            m=matched[(matched.group==u)&(matched.comparison==v)&(matched.train==arm)].iloc[0]
            y2=y+shift*1.55
            lim=m.test_max_granule
            b.barh(y2,2*lim,left=-lim,color=NORMAL,height=.185,edgecolor='none',zorder=.7)
            dot(b,y2,m.effect,m.lo,m.hi,col,sym)
            b.text(.65,y2,f'{m.effect:+.2f}'.replace('-','−'),va='center',ha='right',fontsize=8.8,color=col)
            effects.append(m)
    grid(a,[2,1,0],ylabels,(-.68,1.),[-.6,-.3,0,.3,.6,.9])
    a.set(ylim=(-.49,2.49),xlabel='Within-library log₂ ratio minus the control mean')
    panel(a,'A','The ATAC contrasts recur in two collections')
    sample_legend(a,-.24)
    grid(b,[2,1,0],SHORT,(-.58,.68),[-.5,-.25,0,.25,.5])
    b.set(ylim=(-.49,2.49),xlabel='Mutant − control log₂ ratio after balancing 19 states')
    panel(b,'B','Differences remain after balancing atlas profiles')
    legend(b,[*marks(),Patch(facecolor=NORMAL,edgecolor='none',label='Range from nine granule states alone')],2,-.22)
    write(pd.DataFrame(original),'figure_target_libraries.tsv')
    write(pd.DataFrame(effects),'figure_target_balanced.tsv')
    ex=readtab(OUT/'control_exchange.tsv.gz').query(
       "donor=='P14diff' and bulk_test=='all' and train!='both'")
    eq=[]
    ordered=['pair/P14diff_vs_P63mat','R_gain','G_both','L_acloss']
    for j,key in enumerate(ordered):
        y=3-j
        if j==3:
            c.text(5,y,'Outside the single-state range',color=SOFT,va='center',fontsize=9.1)
        for arm,(col,sym,shift) in ARM.items():
            v=ex[(ex.train==arm)&(ex.a==key)].iloc[0]
            eq.append(v)
            if j==3:
                assert not np.isfinite(v.q_min)
                continue
            point=100*v.q_point
            dot(c,y+shift,point,100*v.q_min,100*v.q_max,col,sym)
            c.text(97,y+shift,f'{point:.1f}%',va='center',ha='right',color=col,fontsize=8.7)
    grid(c,[3,2,1,0],['P14 diff. / P63 markers',*SHORT],(-1.5,100),[0,20,40,60,80,100])
    c.set(ylim=(-.54,3.54),xlabel='Control ATAC replaced by P14 differentiating signal (%)')
    panel(c,'C','One replacement fraction cannot fit all four ratios')
    legend(c,marks(),2,-.23)
    write(pd.DataFrame(eq),'figure_exchange.tsv')
    proj=readtab(OUT/'projection.tsv').query("mode=='main' and assay=='end' and scale=='anchor' and group=='whole'")
    order=['mature','states','fine','strata']
    z=proj.set_index('basis').loc[order].reset_index()
    for j,row in enumerate(z.itertuples()):
        y=3-j
        for delta,col,num in [(.16,WT,100*row.control_fraction),(-.16,KO,100*row.fraction)]:
            d.barh(y+delta,num,height=.24,color=col,alpha=.87,edgecolor='none')
            if col==KO:
                d.plot(100*np.array([row.leave_library_min,row.leave_library_max]),[y+delta]*2,
                       lw=1.5,c=INK,solid_capstyle='round')
            xpos=num+2.2 if col==WT else max(num,100*row.leave_library_max)+1.9
            d.text(xpos,y+delta,f'{num:.1f}%',va='center',ha='left',color=col,fontsize=8.6)
    grid(d,[3,2,1,0],['11 P63 classes','Add eight earlier states','Split P14 and P63','19 profiles in 40 strata'],(0,103),[0,25,50,75,100])
    d.set(ylim=(-.5,3.5),xlabel='Share of cross-collection covariance in the linear span (%)')
    panel(d,'D','Normal profiles fit controls better than changes')
    legend(d,[Patch(facecolor=WT,label='Controls'),Patch(facecolor=KO,label='Genotype change'),
              Line2D([0],[0],c=INK,lw=1.4,label='Drop one library')],3,-.23)
    write(z,'figure_projection.tsv')
    save_figure(fig,'targets')


def age():
    fig=plt.figure(figsize=(13.3,8.6))
    area=fig.add_gridspec(2,2,left=.18,right=.97,bottom=.14,top=.87,wspace=.64,hspace=.63)
    a,b,c,d=[fig.add_subplot(q) for q in area]
    fig.suptitle('Differentiating granule markers depend on the age and state comparison',
                 x=.04,y=.992,ha='left',fontsize=15.5,fontweight='bold')
    fig.text(.04,.944,'Adult ATAC used six male libraries per genotype. F and M denote the female and male atlas series. Intervals in A and D use library variation.',color=SOFT,fontsize=9.7)
    set_a=readtab(OUT/'age_markers.tsv.gz').query("assay=='end' and subset=='all' and bulk_test=='all'")
    shows=[('P14mat','rank500'),('P14mat','published'),('P14mat','conditional'),
           ('P14diff','rank500'),('P14diff','published'),('P14diff','conditional'),
           ('P04P07diff','conditional')]
    ylabs=['P14 mature, top / bottom','P14 mature, published','P14 mature, adjusted',
           'P14 diff., top / bottom','P14 diff., published','P14 diff., adjusted','P4–7 diff., adjusted']
    points = [6.6,5.6,4.6,3.3,2.3,1.3,0.]
    chosen=[]
    for (step,method),y in zip(shows,points):
        tags = ['F'] if method=='published' else ['F','M']
        for arm in tags:
            row = set_a[(set_a.step==step)&(set_a.method==method)&(set_a.train==arm)].iloc[0]
            chosen.append(row)
            col,sym,shift = ARM[arm] if method!='published' else (INK,'D',0.)
            dot(a,y+1.45*shift,row.effect,row.lo,row.hi,col,sym,5.1)
    grid(a,points,ylabs,(-.24,.9),[-.2,0,.2,.4,.6,.8])
    for h in [3.95,.65]: a.axhline(h,color=GRID,lw=.7)
    a.set(ylim=(-.6,7.15),xlabel='Adult mutant − control log₂ ATAC ratio')
    panel(a,'A','Marker definitions change the apparent direction')
    legend(a,[*marks(),Line2D([0],[0],marker='D',c=INK,ls='none',ms=4,label='Published labels')],3,-.23)
    write(pd.DataFrame(chosen),'figure_age_definitions.tsv')
    source=readtab(OUT/'age_direct.tsv.gz').query(
        "region=='main' and group=='P04P07diff' and rule=='main' and bulk_test=='all' and assay=='end'")
    p=readtab(OUT/'age_direct_profiles.tsv.gz').query("role=='test'")
    c0=readtab(OUT/'age_direct_libraries.tsv.gz').query("assay=='end'").set_index('fit_id')
    ref_figure=[]
    listed=['P04pro','P07pro','P04diff','P07diff','P14diff','P04mat','P07mat','P14mat','P63mat']
    xnames=['P4','P7','P4','P7','P14','P4','P7','P14','P63']
    pos=np.array([0.,1.,2.7,3.7,4.7,6.4,7.4,8.4,9.4])
    for arm,(color,sym,shift) in ARM.items():
        row=source[source.train==arm].iloc[0]
        r=p[p.fit_id==row.fit_id].set_index('state').loc[listed].reset_index()
        r['relative']=r.ratio-r.loc[r.state.eq(GC),'ratio'].item()
        ref_figure.append(r.assign(train=arm,ref=row.normal_test))
        b.scatter(pos+shift,r.relative,s=30,marker=sym,color=color,ec='white',lw=.55,zorder=4)
    b.axvspan(2.05,5.37,facecolor='#ecf5f2',zorder=-1)
    b.axhline(0,c=SOFT,ls=(0,(3,3)),lw=.9)
    b.set_xticks(pos,xnames)
    b.set_xlim(-.65,10.05)
    b.set_ylim(-.86,.84)
    b.set_ylabel('Normal log₂ ratio relative to P63')
    b.grid(axis='y',lw=.55,c=GRID)
    for label,at in [('Progenitor',.5),('Differentiating',3.7),('Mature',7.9)]:
        b.text(at,-.16,label,transform=b.get_xaxis_transform(),ha='center',va='center',fontsize=9)
    panel(b,'B','A direct comparison separates P4–7 from P14')
    legend(b,marks(),2,-.235)
    write(pd.concat(ref_figure),'figure_age_normal.tsv')
    examples=[]
    u=readtab(OUT/'age_direct.tsv.gz').query(
       "region=='main' and rule=='main' and bulk_test=='all' and assay=='end'")
    labels=[]
    for j,(key,label) in enumerate([('P04P07diff','Differentiating'),('P04P07mat','Mature')]):
        for k,arm in enumerate(['F','M']):
            row=u[(u['group']==key)&(u.train==arm)].iloc[0]
            v=c0.loc[row.fit_id,NAMES].to_numpy(float)
            yy=3-2*j-k
            np.testing.assert_allclose(stat(v)['effect'],row.effect,atol=1.e-9)
            off=sample_points(c,yy,v)
            labels.append(f'{label}, {arm} selects')
            for name,value in zip(NAMES,v):
                examples.append(dict(group=key,train=arm,sample=name,control_mean=off,ratio=value,centered=value-off))
    grid(c,[3,2,1,0],labels,(-.165,.26),[-.15,-.10,-.05,0,.05,.10,.15,.20,.25])
    c.axhline(1.5,c=GRID,lw=.7)
    c.set(ylim=(-.5,3.5),xlabel='P4–7 / P14 log₂ ratio minus the control mean')
    panel(c,'C','Adult ATAC favors the earlier differentiating sites')
    sample_legend(c,-.24)
    write(pd.DataFrame(examples),'figure_age_libraries.tsv')
    groups=readtab(OUT/'cell_reselection.tsv').query("bulk_test=='all'")
    shuffle=readtab(OUT/'reassigned_summary.tsv')
    rows=[]
    for j,name in enumerate(['equal','depth','time','time_depth']):
        for arm,(color,sym,shift) in ARM.items():
            y=3-j+shift*1.5
            row=groups[(groups.train==arm)&(groups['mode']==name)].iloc[0]
            if name.startswith('time'):
                bounds=shuffle[(shuffle.train==arm)&(shuffle.rule==name)].iloc[0]
                d.barh(y,bounds.p975-bounds.p025,left=bounds.p025,height=.2,color=NORMAL,zorder=.8)
            dot(d,y,row.effect,row.lo,row.hi,color,sym)
            rows.append(row)
    grid(d,[3,2,1,0],['Equal nucleus weights','Match fragment count','Match pseudotime','Match both'],(-.015,.20),[0,.05,.10,.15,.20])
    d.set(ylim=(-.57,3.57),xlabel='Adult mutant − control log₂ P4–7 / P14 ATAC ratio')
    panel(d,'D','Pseudotime matching weakens this distinction')
    legend(d,[*marks(),Patch(facecolor=NORMAL,label='Middle 95% after reassigning reference weights')],2,-.225)
    write(pd.DataFrame(rows),'figure_age_cells.tsv')
    save_figure(fig,'ages')


if __name__=='__main__':
    targets()
    age()
