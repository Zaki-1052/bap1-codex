# investigations/fragments/history_figure.py
"""Show every raw H3K27ac library and the consequences of alternative normal marker definitions."""
from common import *
from graphics import *
from matplotlib.ticker import MultipleLocator

ROOT=R/'investigations/fragments'
DATA=ROOT/'results'
K=['H3K27acEarly','H3K27acLate']
COL=['#2a7997','#8b477f']
LEG=['P12','Adult']
SPEC=[
    ('FrankLate','FrankEarly','P60 vs P7 peaks'),
    ('FrankLateBoth','FrankEarlyBoth','Same, open both ages'),
    ('GC_mature_P14','GC_mature_P4P7','Mature P14 vs P4–7'),
    ('GC_mature_P63','GC_mature_P14','Mature P63 vs P14')]


def select(i):
    vals=[];fits=[]
    for j,tag in enumerate(K):
        a=read(DATA/(tag+'_ratios.tsv.gz'))
        m=read(DATA/(tag+'_effects.tsv'))
        num,den,name=SPEC[i]
        u="numerator==@num and denominator==@den and method=='unique' and metric=='core_ratio'"
        f=m.query(u+" and adjust=='collection'")
        y=a.query(u).copy()
        assert len(f)==1 and len(y)==(8 if j==0 else 10)
        y['collection_id']=1+pd.Categorical(y.collection).codes
        y['centered']=y.value-y.loc[y['gt'].eq('ctrl'),'value'].mean()
        np.testing.assert_allclose(y[y['gt']=='mut'].centered.mean(),f.delta.item())
        vals.append(y.assign(name=name,stage=LEG[j]))
        fits.append(f.assign(name=name,stage=LEG[j]))
    return pd.concat(vals,ignore_index=True),pd.concat(fits,ignore_index=True)


def points(ax,v,z):
    for j,tag in enumerate(LEG):
        d=v.loc[v.stage.eq(tag)]
        for k,gt in enumerate(['ctrl','mut']):
            a=d[d['gt'].eq(gt)].copy().sort_values('collection_id')
            m=j*2.45+k
            pos=np.linspace(-.21,.21,len(a))
            for ell,row in enumerate(a.itertuples()):
                ax.scatter(m+pos[ell],row.centered,s=44,color=COLORS[gt],edgecolors='white',
                           marker=['o','^','s'][row.collection_id-1],zorder=4,linewidth=.7)
            ax.plot([m-.24,m+.24],[a.centered.mean()]*2,lw=1.8,color=COLORS[gt],zorder=3)
        ax.text(j*2.45+.5,.99,tag,transform=ax.get_xaxis_transform(),va='top',ha='center',weight='bold')
        r=z[z.stage==tag].iloc[0]
        ax.text(j*2.45+.5,.91,'Δ '+f'{r.delta:+.2f}'.replace('-','−'),transform=ax.get_xaxis_transform(),va='top',ha='center')
    ax.set_xticks([0,1,2.45,3.45],['Ctrl','Mut','Ctrl','Mut'])
    ax.set_xlim(-.55,4.0)
    reference(ax)
    zero(ax)
    ax.set_ylabel('log₂ ratio relative to control mean')
    ax.axvline(1.73,color=GRID,lw=.8)


def estimates(ax,d,order):
    ax.axvline(0,color=SOFT,ls=(0,(3,3)),lw=.8)
    ax.set_axisbelow(True)
    ax.grid(axis='x',color=GRID,lw=.6)
    for i,lab in enumerate(order):
        for j,stage in enumerate(LEG):
            t=d.loc[d.name.eq(lab)&d.stage.eq(stage)]
            assert len(t)==1
            r=t.iloc[0];v=-i+.125-.25*j
            ax.plot([r.lo,r.hi],[v,v],color=COL[j],lw=1.6)
            ax.scatter(r.delta,v,s=34,facecolor=COL[j],edgecolors='white',lw=.5,zorder=3)
    ax.set_yticks(-np.arange(len(order)),order)
    ax.set_ylim(-len(order)+.55,.47)
    ax.set_xlabel('Mutant − control in log₂ ratio')
    ax.spines['left'].set_visible(False)
    ax.tick_params(axis='y',length=0)


def main():
    parts=[select(i) for i in range(len(SPEC))]
    y,z=[pd.concat(v,ignore_index=True) for v in zip(*parts)]
    write(y,DATA/'ac_age_points.tsv',float_format='%.10g')
    d=read(DATA/'history_frag.tsv.gz')
    d=d.query("width==500 and method=='unique' and chrom_split==-1 and assay in @K")
    sets=[('frank','detection','original','By peak calls'),
          ('frank','quintiles','Frank','By signal ratio'),
          ('lineage','quintiles','Frank','Whole cerebellum'),
          ('lineage','quintiles','Zhao','Labeled granule cells')]
    q=[]
    for source,rule,ref,name in sets:
        u=d[(d.panel==source)&(d.model==rule)&(d.reference==ref)]
        assert len(u)==2
        q.append(u.assign(name=name,stage=u.assay.map(dict(zip(K,LEG)))))
    w=pd.concat(q)
    write(pd.concat([z,w],ignore_index=True)[['name','stage','delta','lo','hi','se','df','n_perm','p_perm']],
          DATA/'ac_age_plot.tsv',float_format='%.10g')
    fig=plt.figure(figsize=(11.1,7.35))
    gs=fig.add_gridspec(2,2,left=.16,right=.98,bottom=.19,top=.89,wspace=.78,hspace=.63)
    a,b,c,e=[fig.add_subplot(gs[i,j]) for i,j in [(0,0),(0,1),(1,0),(1,1)]]
    points(a,*parts[0]);a.set_ylim(-.87,.82);a.yaxis.set_major_locator(MultipleLocator(.3))
    points(b,*parts[3]);b.set_ylim(-.165,.34);b.yaxis.set_major_locator(MultipleLocator(.1))
    panel(a,'A','H3K27ac at P60 vs P7 peaks')
    panel(b,'B','H3K27ac at P63 vs P14 markers')
    estimates(c,z,[s[2] for s in SPEC])
    estimates(e,w,[s[3] for s in sets])
    c.set_xlim(-.75,.58);e.set_xlim(-.75,.58)
    panel(c,'C','Different stages of maturation')
    panel(e,'D','How sites are selected')
    fig.text(.04,.972,'The adult acetylation response depends on which developmental change the sites represent',
             fontsize=13.2,weight='bold',ha='left')
    fig.text(.04,.08,'A–B   Each symbol is one library. Shapes distinguish collections within age. Horizontal lines show means. Axes differ.',fontsize=9)
    fig.text(.04,.050,'C–D   Genotype effects with 95% intervals adjusted for collection. P12, 4 per genotype. Adult, 5 per genotype. All counts use ±500 bp.',fontsize=9)
    fig.text(.04,.02,'D   Upper two rows use the P14-active DNase panel. Lower two use the same atlas sites and different normal age studies.',fontsize=9)
    fig.legend(handles=[Line2D([0],[0],marker='o',markersize=6,color=k,lw=1.8,label=s) for k,s in zip(COL,LEG)],
               loc='lower right',ncol=2,bbox_to_anchor=(1.,.087),fontsize=9,frameon=False)
    save(fig,ROOT/'figures/age_fragments')


if __name__=='__main__':main()
