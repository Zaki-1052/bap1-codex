# investigations/kinetics/example.py
"""An explicit post hoc solution and its dependence on a free transition."""
from circulation import *
from graphics import INK,SOFT,GRID,WT,KO,HMC,MC,TOTAL,save,reference,panel,plt,Line2D

CYCLE='#803c72'
STRAIGHT='#747f8a'


def exact(kind,x):
    left,right={'gain':(.5,1.),'loss':(.1,.25)}[kind]
    def gap(q):
        ans=solve(x,kind,q)
        assert ans['status']=='fitted' and ans['roots']==1
        return ans['h_miss_low']
    value=brentq(gap,left,right)
    rec=solve(x,kind,value)
    assert abs(rec['h_miss_low'])<1e-6
    m=generator(kind,rec['a'],rec['b'],value)
    for start,end,alpha in [(x[0],x[1],1.),(x[2],x[3],rec['t_min'])]:
        f=solve_ivp(lambda t,z:m@z,[0.,alpha],start,rtol=1e-11,atol=1e-12,method='DOP853')
        assert f.success
        np.testing.assert_allclose(f.y[:,-1],end,atol=1.e-6)
    return dict(direction=kind,selected_rate=value,**rec)


def draw(data,q,curves):
    fig,axs=plt.subplots(1,2,figsize=(11.5,5.05),gridspec_kw={'width_ratios':[1.06,1.]})
    fig.subplots_adjust(top=.755,bottom=.246,left=.072,right=.98,wspace=.27)
    fig.text(.015,.945,'The same DNA endpoints admit different paths through 5hmCG',color=INK,fontsize=15,weight='bold')
    fig.text(.015,.888,'Normally losing windows   •   Illustrations constrained by two ages in cerebellar DNA   •   No intermediate ages measured',
             fontsize=10,color=SOFT)
    a=axs[0]
    panel(a,'A','Three paths from the P12 mutant mean')
    colors=[STRAIGHT,WT,CYCLE]
    for i,(tag,c) in enumerate(zip(['linear','two_steps','cycle'],colors)):
        r=curves[curves.path==tag]
        a.plot(r.total,r.h,c=c,lw=1.8,ls='--' if not i else '-',zorder=2)
        v=r.iloc[-1]
        a.scatter(v.total,v.h,s=40,facecolor=c,edgecolor='white',lw=.75,zorder=4)
        a.text(v.total-.95,v.h+(.5 if i==2 else -.27 if i==1 else .0),
               f'{v.h:.2f}%',color=c,weight='bold',ha='left',va='center',fontsize=8.8)
    a.scatter(100.-data[2,0],data[2,2],marker='o',s=55,c=KO,ec='white',lw=.8,zorder=6)
    a.text(100.-data[2,0]-.1,data[2,2]-.9,'P12',ha='center',color=KO,weight='bold',fontsize=9)
    a.scatter(100.-data[3,0],data[3,2],marker='o',s=93,facecolor='none',edgecolor=KO,lw=1.6,zorder=6)
    a.set(xlim=(69.,39.),ylim=(10.7,25.5),xticks=[65,60,55,50,45,40],yticks=[12,15,18,21,24],
          ylabel='5hmCG (%)',xlabel='5mCG + 5hmCG (%)      →   Less modified CG')
    reference(a)
    a.legend(handles=[Line2D([],[],color=c,lw=1.8,label=s,ls=ls) for c,s,ls in zip(colors,
               ['Linear','Two steps','Three steps, fitted'],['--','-','-'])],loc='lower right',fontsize=8.5)
    b=axs[1];panel(b,'B','Prediction in held-out pools')
    keys=['at_least_20','ac_down','ac_up']
    for j,key in enumerate(keys):
        r=q[(q.selection==key)&(q.direction=='loss')&(q.trained=='loss')&(q.metric=='h')].iloc[0]
        for label,c,p in [('observed',KO,.20),('predicted',WT,0.),('linear',STRAIGHT,-.20)]:
            y=r[label]
            b.plot([14.,y],[2-j+p]*2,c=c,alpha=.75,lw=1.2)
            b.scatter(y,2-j+p,s=35,c=c,edgecolor='white',lw=.6,zorder=5)
            b.text(y+.33,2-j+p,f'{y:.1f}',va='center',fontsize=8.6,color=c,weight='bold')
    b.set(yticks=[0,1,2],yticklabels=['Higher H3K27ac','Lower H3K27ac','All'],xticks=[15,18,21,24,27],
          xlim=(14,27),ylim=(-.92,2.6),xlabel='Adult mutant 5hmCG (%)')
    b.tick_params(axis='y',length=0)
    b.grid(axis='x',color=GRID,lw=.6);b.set_axisbelow(True)
    b.legend(handles=[Line2D([],[],c=c,lw=1.7,label=s) for c,s in [(KO,'Observed'),(WT,'Two steps'),(STRAIGHT,'Linear')]],
          ncols=3,fontsize=8.4,loc='lower right',bbox_to_anchor=(1.,-.005),columnspacing=1)
    fig.text(.015,.125,'A uses the observed adult mutant sum for all three predictions. The red circle is the observed adult 5hmCG. The three-step example\n'
       'uses the observed 5hmCG to select the third rate. B uses a time fraction learned from other chromosomes in the\n'
       'other sex. Of 15,601–16,400 windows, 2,952–3,075 have lower and 2,241–2,395 have higher mutant H3K27ac. Rates are illustrative.',
         color=SOFT,fontsize=9.1,linespacing=1.42,va='top')
    save(fig,OUT.parent/'figures/paths')


def main():
    d=read(OUT/'endpoints.tsv')
    inputs={kind:retrieve(d[(d.direction==kind)&(d.selection=='at_least_20')]) for kind in ['gain','loss']}
    matched=pd.DataFrame([exact(k,x) for k,x in inputs.items()])
    write(matched,OUT/'exact_example.tsv',float_format='%.12g')
    print(matched[['direction','selected_rate','first_oxidation','further_oxidation','formation','t_min','h_miss_low']])
    x=inputs['loss']
    cs,ce,ms,me=x
    fit0=flows.compare(cs,ce,ms,me,'loss')
    f=matched.query("direction=='loss'").iloc[0]
    gen=generator('loss',f.a,f.b,f.selected_rate)
    model=flows.Path('loss',fit0['first'],fit0['second'])
    rows=[]
    for t in np.linspace(0.,1.,160):
        for tag,y in [('linear',ms+t*fit0['progress_linear']*(ce-cs)),
                      ('two_steps',model.predict(ms,t*fit0['progress'])),('cycle',evolve(gen,t*f.t_min)@ms)]:
            rows.append(dict(path=tag,fraction=t,total=y[1]+y[2],m=y[1],h=y[2]))
    out=pd.DataFrame(rows)
    for _,q in out.groupby('path'):
        assert np.all(np.diff(q.total)<0) and np.isclose(q.total.iloc[-1],me[1]+me[2])
    write(out,OUT/'figure_paths.tsv',float_format='%.11g')
    draw(x,read(OUT/'heldout.tsv'),out)


if __name__=='__main__':main()
