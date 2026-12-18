# investigations/composition/code/display.py
"""Reference diagnostic using two CG contrasts, actual library pairs, and estimated marker weights."""
from mixtures import *
from graphics import *
from scipy.spatial import ConvexHull
from matplotlib.patches import Polygon
from matplotlib.ticker import MultipleLocator
FIG=HERE/'figures'
FIG.mkdir(exist_ok=True)
SPEC=['all_tiles','primary']
REF='#617a90'
SHADE='#e5edf3'

def data(mode):
    d=read(TAB/f"mixture_weights_{mode}.tsv")
    a=[]
    for name,g in d.groupby('spec'):
        g=g.set_index("library").loc[KEYS]
        assert g.index.tolist()==KEYS
        if name in ["region","group"]:
            cols=GEXT if name=="region" else CGROUPS
            assert g.Granule.isna().all() and g[cols].notna().all().all()
            v=g[cols].sum(axis=1).values*100
        else:
            assert g.Granule.notna().all()
            v=g.Granule.to_numpy()*100
        a.append(dict(spec=name,**dict(zip(KEYS,v))))
    res=genotype_summary(pd.DataFrame(dict(spec=[g['spec'] for g in a])),np.array([[q[k] for k in KEYS] for q in a]))
    by=res.set_index("spec")
    chg=by.loc["all_tiles",KEYS].to_numpy(float)-by.loc["primary",KEYS].to_numpy(float)
    outcome=genotype_summary(pd.DataFrame(dict(spec=["all_minus_masked"])),chg.reshape(1,8))
    result=pd.concat([res,outcome])
    write(result,TAB/f'granule_fit_{mode}.tsv')
    return result.set_index('spec')

def hull(p):
    # All differences of convex combinations are in the convex hull of all pairwise differences.
    diff=(p[None]-p[:,None]).reshape(-1,2)
    geom=ConvexHull(diff)
    return diff[geom.vertices]

def figure(mode):
    panel_labels=['Lower ATAC\ncenter','Lower ATAC\nflanks','Higher ATAC\ncenter','Higher ATAC\nflanks']
    values=read(TAB/f"reference_targets_{mode}.tsv",dtype={'half':str})
    t=values.query("half=='pooled' and type in @NAMES and panel in @CORE").pivot(index='type',columns='panel',values='calibrated')
    arr=t.loc[NAMES,CORE].to_numpy()
    space=arr[:,:2]-arr[:,2:]
    outline=hull(space)
    x=read(TAB/f'lab_targets_{mode}.tsv').set_index("panel").loc[CORE]
    v=x[KEYS].to_numpy()
    d=(v[:2]-v[2:]).T
    d=d[4:]-d[:4]
    results=data(mode)
    pred=read(TAB/f'mixture_predictions_{mode}.tsv')
    assert not pred.duplicated(['panel','spec']).any()
    fig=plt.figure(figsize=(11.3,7.75))
    g=fig.add_gridspec(2,2,width_ratios=[1.15,1],height_ratios=[1.1,1],hspace=.59,wspace=.36)
    p0,p1,p2,p3=[fig.add_subplot(g[i,j]) for i in range(2) for j in range(2)]
    panel(p0,"A","Granule cells have the lowest modified CG")
    p0.grid(axis='y',lw=.7,color=GRID,zorder=0)
    for name,p in zip(NAMES,arr):
        p0.plot([0,1],p[[0,2]],c=HMC if name=="Granule" else REF,marker='o',
           ms=6 if name=='Granule' else 4,lw=2.4 if name=='Granule' else 1.1,alpha=1 if name=='Granule' else .72)
    p0.text(-.06,arr[0,0],"Granule",color=HMC,fontsize=9.1,ha="right",va='center',fontweight="bold")
    p0.text(-.06,arr[1,0],"Purkinje",color=REF,fontsize=9.1,ha="right",va='center')
    p0.text(1.06,arr[-1,2],"Endothelial",color=REF,fontsize=9.1,ha='left',va="center")
    p0.set_xticks([0,1],["Lower ATAC","Higher ATAC"])
    p0.set_xlim(-.52,1.56);p0.set_ylim(0,74)
    p0.set_ylabel("Modified CG in reference classes (%)")
    p0.tick_params(axis="x",length=0)
    panel(p1,"B","The observed shifts lie outside this model")
    p1.add_patch(Polygon(outline,closed=True,fc=SHADE,ec=REF,lw=1.2,zorder=1))
    for k,scale in enumerate([.5,.1]):
        p1.add_patch(Polygon(outline*scale,closed=True,fc=['#c4d4df',REF][k],ec=REF,lw=1.,zorder=2+k))
    p1.axvline(0,lw=.5,color=SOFT,ls=':',zorder=0);p1.axhline(0,lw=.5,color=SOFT,ls=':',zorder=0)
    p1.scatter(*d.T,s=32,fc=KO,ec='white',lw=.6,zorder=4)
    p1.annotate('Four genotype contrasts',d[np.argmax(d[:,1])],xytext=(-27,4.93),
                color=KO,fontsize=8.8,ha='left',va='center',arrowprops=dict(arrowstyle='-',color=KO,lw=.85))
    p1.text(28,-4.38,"Light to dark allows up to\n100%, 50% or 10% exchange.",fontsize=8.7,color=SOFT,ha="right")
    p1.set_ylim(-5,5.8);p1.set_xlim(-30,30)
    p1.set_ylabel("Flank contrast (pp)")
    p1.set_xlabel("Center contrast (pp)")
    panel(p2,"C","Marker choice changes the inferred shift")
    for k,name in enumerate(SPEC):
        z=results.loc[name,KEYS].to_numpy(float)
        for j in range(4):
            p2.plot([3*k,3*k+1],[z[j],z[j+4]],color=GRID,lw=1.5,zorder=1)
        for offset,color in [(0,WT),(1,KO)]:
            values=z[offset*4:(offset+1)*4]
            p2.scatter(np.full(4,3*k+offset),values,s=38,color=color,ec="white",lw=.7,zorder=4)
            p2.plot(3*k+offset+np.array([-.25,.25]),[values.mean()]*2,c=color,lw=1.6,zorder=3)
        p2.text(3*k+.5,91.3,f"{results.loc[name,'delta']:+.1f} pp",ha="center",va='center',fontsize=10,fontweight='bold')
    p2.set_ylabel("Fitted granule weight (%)")
    p2.set_xticks([0,1,3,4],["Control","Mutant","Control","Mutant"])
    p2.set_ylim(71,93);p2.set_xlim(-.68,4.68)
    p2.text(.5,66.5,"All eligible tiles",ha='center',color=SOFT,fontsize=9.4)
    p2.text(3.5,66.5,"Away from peaks",ha='center',color=SOFT,fontsize=9.4)
    p2.axvline(2,c=GRID,lw=1.0)
    p2.yaxis.set_major_locator(MultipleLocator(5))
    reference(p2)
    panel(p3,"D","Neither fit predicts the observed changes")
    colors=[KO,REF,HMC]
    positions=np.arange(4)
    p3.axhline(0,color=SOFT,lw=.7)
    for j,(name,label) in enumerate(zip(['observed',*SPEC],['Observed','All tiles','Away'])):
        v=x if j==0 else pred[pred.spec==name].set_index("panel").loc[CORE]
        d=v.delta.to_numpy()
        err=np.stack([d-v.lo.to_numpy(),v.hi.to_numpy()-d])
        p3.errorbar(positions+.22*(j-1),d,yerr=err,fmt='o',markersize=5,capsize=2.3,color=colors[j],lw=1.2,label=label)
    p3.set_ylabel("Mutant − control (pp)")
    p3.set_xticks(positions,panel_labels,fontsize=8.3);p3.set_ylim(-4.5,15.8);p3.set_xlim(-.58,3.52)
    p3.legend(loc="upper right",ncols=3,fontsize=8.4,handletextpad=.1,columnspacing=.4,borderaxespad=.02)
    reference(p3)
    for ax in [p0,p1,p2,p3]:ax.set_axisbelow(True)
    title="How much could the mixture of adult nuclei explain?"
    fig.suptitle(title,x=.07,y=1.01,ha='left',fontweight='bold',fontsize=15.5)
    fig.text(.07,.958,"ATAC lower or higher in mutant adults   ·   3,782 and 8,266 sites   ·   391 reference nuclei from 12 classes",fontsize=10,color=SOFT)
    mtxt='5mCG + 5hmCG' if mode=='sum' else 'full modCG'
    fig.text(.07,-.007,f"B shows the change in {mtxt} (mutant − control) at lower minus higher ATAC sites, in percentage points (pp).",fontsize=8.9,color=SOFT)
    fig.text(.07,-.034,"Each contrast pairs libraries by sex and batch. Intervals in D use those four pairs. Reference classes omit immature cells.",fontsize=8.9,color=SOFT)
    save(fig,FIG/('adult_'+mode))

if __name__=="__main__":
    p=ArgumentParser()
    p.add_argument('--mode',default='sum',choices=['sum','mod'])
    figure(p.parse_args().mode)
