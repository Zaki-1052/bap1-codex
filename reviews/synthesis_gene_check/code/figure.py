# reviews/synthesis_gene_check/code/figure.py
"""Illustrate actual equidistant CpGs and paired comparisons of adult 5hmCG share changes."""
from inputs import np, pd, register, read, OUT, HERE, save, report_inputs
from scipy.stats import rankdata, spearmanr
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D

navy,soft,grid,same,other,peak="#14334b","#455c71","#d8e1eb","#00766e","#b35610","#723d78"
mpl.rcParams.update({"font.family":"DejaVu Sans","font.size":9,"axes.edgecolor":soft,
                    "xtick.color":soft,"ytick.color":soft,"axes.labelcolor":navy,"text.color":navy,
                    "axes.spines.right":False,"axes.spines.top":False,"axes.linewidth":.7,
                    "pdf.fonttype":42,"axes.titlesize":10,"xtick.labelsize":8,"ytick.labelsize":8})

def motion(d,tag):
    h = d[[f"{tag}_H{i}" for i in range(8,16)]].values
    m = d[[f"{tag}_M{i}" for i in range(8,16)]].values
    assert (m+h>0).all()
    f = 100*h/(m+h)
    return np.stack([(f[:,4+k::2]-f[:,k:k+4:2]).mean(1) for k in [0,1]],axis=1)

def draw():
    z=read(OUT/"mirror_covariates.tsv")
    d=pd.read_parquet(register(OUT/"direct_mirror.parquet")).set_index("peak").loc[z.loc[z.all_defined,"peak"]].reset_index()
    f=read(OUT/"mirror_test.tsv").query("metric=='F'").set_index(["split","model"])
    profile=d[["n_anchor","n_pairs","mean_radius"]]
    location=d.loc[np.log(profile/profile.median()).abs().sum(axis=1).idxmin()]
    assert location.peak==23382 and location.focal_name=="Prep" and location.other_name=="Popdc3"
    pairs=read(OUT/"mirror_pairs.tsv.gz")
    anchors=read(OUT/"mirror_anchors.tsv.gz")
    pairs=pairs[pairs.peak.eq(location.peak)]
    a=anchors.loc[anchors.peak.eq(location.peak),"anchor"]
    assert len(a)==52 and len(pairs)==86
    fig=plt.figure(figsize=(11.7,7.2),facecolor="white")
    fig.text(.05,.946,"Changes in the 5hmCG share track the gene that contains the peak",size=16,weight="bold")
    fig.text(.05,.906,"Adult Bap1 mutant minus control in mouse cerebellar nuclei    •    746 disjoint gene pairs    •    Four DNA pools per genotype",size=10,color=soft)
    fig.text(.05,.847,"A    Matched distances on opposite sides of an H2AK119ub gain peak",weight="bold",size=11)
    ax=fig.add_axes([.08,.645,.84,.17])
    p=location
    x=lambda v:(v-p.center)/1000
    ax.set_xlim(-79,79)
    ax.set_ylim(-.45,1.1)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xticks(np.arange(-60,61,20))
    ax.set_xlabel("Distance from the mean position of the 52 measured peak CpGs (kb)",labelpad=3)
    for y,g,c in [(.65,"focal",same),(.65,"other",other)]:
        start=x(p[g+"_start"])
        end=min(x(p[g+"_end"]),78)
        ax.annotate("",(end,y),(start,y),arrowprops=dict(arrowstyle="-|>",lw=2.7,color=c))
        labelx=-54 if g=="focal" else 56
        ax.text(labelx,y+.12,p[g+"_name"]+("  (continues)" if g=="other" else ""),ha="center",fontstyle="italic",weight="bold",color=c,size=10)
    ax.add_patch(Rectangle((x(p.start),.01),x(p.end)-x(p.start),.85,color=peak,alpha=.18))
    ax.vlines(x(a),-.02,.5,color=peak,lw=.6,alpha=.75)
    ax.text(0,.84,"H2AK119ub gain",color=peak,weight="bold",ha="center")
    for name,label,color,at in [("same","Same gene",same,-54),("neighbor","Other gene",other,54)]:
        ax.vlines(x(pairs[name]),-.02,.5,color=color,lw=.72,alpha=.8)
        ax.text(at,-.27,label+"   ·   86 CpGs",color=color,ha="center",size=9,weight="bold")
    ax.text(0,-.27,"mm10  chr10   ·   45.136 Mb",size=8.5,ha="center",color=soft)
    ax.annotate("",(-41,.25),(-2,.25),arrowprops=dict(arrowstyle="<->",color=soft,lw=.85))
    ax.annotate("",(41,.25),(2,.25),arrowprops=dict(arrowstyle="<->",color=soft,lw=.85))
    fig.text(.05,.517,"B    Change in 5hmCG as a share of typed modifications",weight="bold",size=10.6)
    fig.text(.593,.517,"C    Difference in rank correlations",weight="bold",size=10.6)
    src=d[["chrom","peak","focal_gene_id","other_gene_id"]].copy()
    for k in ["anchor","same","neighbor"]:
        v=motion(d,k)
        for j in [0,1]:
            src[k+str(j+1)]=v[:,j]
    save(src,"figure_points.tsv")
    axes=[]
    for j,tag in enumerate(["same","neighbor"]):
        ax=fig.add_axes([.09+.236*j,.195,.2,.252])
        axes.append(ax)
        col=[same,other][j]
        xx,yy=src.anchor1,src[tag+"2"]
        rr=spearmanr(xx,yy).statistic
        assert abs(rr-f.at[("B1_B2","valid"),tag])<1.e-9
        ax.set_xlim(-2,102); ax.set_ylim(-2,102)
        ax.set_xticks([0,25,50,75,100]); ax.set_yticks([0,25,50,75,100])
        ax.set_axisbelow(True)
        ax.grid(color=grid,lw=.5)
        ax.scatter(100*(rankdata(xx)-.5)/len(xx),100*(rankdata(yy)-.5)/len(xx),s=6,alpha=.45,color=col,linewidth=0)
        ax.set_title(["Same gene","Other gene"][j]+f"     ρ = {rr:.3f}",loc="center",weight="bold",color=col,pad=8)
        if j==0:
            ax.set_ylabel("Comparison CpGs, batch 2\n(percentile rank)",size=8.8)
        else:
            ax.tick_params(axis="y",labelleft=False)
    fig.text(.308,.133,"Gain peak, batch 1 (percentile rank)",ha="center",size=9)
    ax=fig.add_axes([.765,.195,.19,.252])
    cats=[("valid","Unadjusted  (746)"),("all_controls_partial","Adjusted for context  (704)"),
          ("close_expression","Similar control RNA  (352)"),("RNA_change_partial","Including RNA change  (590)")]
    for j,fold in enumerate(["B1_B2","B2_B1"]):
        for i,(k,lab) in enumerate(cats):
            e=f.loc[(fold,k)]
            y=3-i+(.13 if j==0 else -.13)
            ax.plot([e.genome_lo,e.genome_hi],[y,y],lw=1.3,color=navy)
            ax.scatter(e.gap,y,s=28,color=navy if j==0 else "white",edgecolor=navy,zorder=3,linewidth=1)
    ax.set_xlim(-.08,.47)
    ax.set_ylim(-.45,3.55)
    ax.set_yticks(range(4),[q[1] for q in cats][::-1])
    ax.tick_params(axis="y",length=0,pad=7)
    ax.set_xticks([0,.1,.2,.3,.4]);ax.axvline(0,color=soft,lw=1,ls="--",zorder=0)
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("ρ (same) − ρ (other)",labelpad=6)
    ax.legend(handles=[Line2D([],[],marker="o",ms=5,ls="",mfc=c,mec=navy,label=l)
                       for c,l in [(navy,"Peak in batch 1"),("white","Peak in batch 2")]],
              frameon=False,ncol=2,bbox_to_anchor=(1.02,1.02),loc="lower right",borderaxespad=0,
              fontsize=8.2,handletextpad=.4,columnspacing=.85)
    fig.text(.05,.071,"Each dot in B represents one gene pair. Peak and comparison estimates use separate batches, each with two pools per genotype.",color=soft,size=9)
    fig.text(.05,.041,"In C, 95% intervals reflect chromosome omission. Adjustments and RNA subsets change the comparison. A shows genes chosen by geometry.",color=soft,size=9)
    dest=HERE/"figures"
    dest.mkdir(exist_ok=True)
    fig.savefig(dest/"mirror.pdf",metadata={"CreationDate":None})
    fig.savefig(dest/"mirror.png",dpi=180)
    plt.close(fig)
    print("Rendered",len(d),"gene pairs. Selected for display",p.focal_name,p.other_name,p.peak)
    report_inputs("figure")
if __name__=="__main__": draw()
