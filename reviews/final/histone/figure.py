# reviews/final/histone/figure.py
"""Show the denominator and the sample estimates separately for the S1G recount."""
from compare import HERE, read, write, pd, np
import matplotlib as mpl
import matplotlib.pyplot as plt

ink,muted,rule = "#152F43", "#475E6D", "#CED8DD"
cols = {"up":"#067774","dn":"#B74920"}
mpl.rcParams.update({"font.family":"DejaVu Sans", "font.size":10, "text.color":ink,
                     "axes.labelcolor":ink,"axes.edgecolor":rule,"xtick.color":ink,
                     "ytick.color":ink, "pdf.fonttype":42, "svg.fonttype":"none"})
fig = plt.figure(figsize=(12.2,9.0))
def text(x,y,label,size=10,**kwargs):
    return fig.text(x,y,label,fontsize=size,va="center",**kwargs)
def style(ax):
    for axis in ["top","left","right"]:
        ax.spines[axis].set_visible(False)
    ax.tick_params(left=False)
    ax.axvline(0,color="#7C8E9D",linewidth=1,zorder=0)
    ax.set_yticks([])
    ax.tick_params(axis="x",length=3,labelsize=9)
def f(v):
    return f"{v:+.2f}".replace("-","−")
text(.04,.954,"Adult H2AK119ub losses recur at full developmental peaks",19,weight="bold")
text(.04,.912,"The excess weakens at 401 bp summits and within regions marked by H3K27me3 alone in adult controls.",11)
text(.04,.852,"A   How often does the adult mutant show a change in the same direction as normal development?",12,weight="bold")
ax = fig.add_axes([.632,.517,.224,.253])
style(ax)
ax.set_xlim(-.7,1.55)
ax.set_xticks([-.5,0,.5,1,1.5])
ax.set_ylim(-.5,5.5)
for xpos,header in zip([.042,.309,.466,.658,.879],["Normal change and region","Same direction","Other regions","log₂ odds ratio","Estimate"]):
    text(xpos,.8,header,10,weight="bold")
for y in [.769,.643]:
    fig.add_artist(plt.Line2D([.04,.956],[y,y],transform=fig.transFigure,lw=.8,color=rule,zorder=0))
z = read("enrichment.tsv").query("norm=='none' and group==response")
rows=[]
for i,(group,region,scope,title) in enumerate([
    ("up","full","all","Gain   ·   full peak"),
    ("up","summit","all","Gain   ·   summit"),
    ("up","full","ac_only","Gain   ·   full peak, H3K27ac only"),
    ("dn","full","all","Loss   ·   full peak"),
    ("dn","summit","all","Loss   ·   summit"),
    ("dn","full","me3_only","Loss   ·   full peak, H3K27me3 only")]):
    q=z[(z.group==group)&(z.region==region)&(z.scope==scope)]
    assert len(q)==1
    item=q.iloc[0]
    rows.append(item)
    y=.517+(5.5-i)*.253/6
    text(.042,y,title,color=cols[group])
    text(.31,y,f"{item.hits:,} / {item.n:,}")
    text(.467,y,f"{item.ref_hits:,} / {item.ref_n:,}")
    ax.plot([item.lo,item.hi],[5-i]*2,lw=2,color=cols[group])
    ax.scatter(item.log2OR,5-i,s=34,color=cols[group],zorder=3)
    text(.887,y,f(item.log2OR),color=cols[group],weight="bold")
write(pd.DataFrame(rows),"figure_odds.tsv")
text(.04,.456,"Each comparison uses the same region definition in both columns. Bars span the middle 95% of 10,000 chromosome resamples.",9.5,color=muted)
text(.04,.4,"B   How does the continuous signal compare before and after matching?",12,weight="bold")
text(.04,.366,"Adult mutant minus control, relative to other full peaks. Each dot is one of six comparisons matched by sex, age and collection.",9.7,color=muted)
dots = fig.add_axes([.39,.155,.46,.17])
style(dots)
dots.set_xlim(-.32,.32)
dots.set_ylim(-.5,3.5)
dots.set_xticks(np.arange(-.3,.31,.1))
dots.set_xlabel("Difference in mean log₂(CPM + 0.25)",fontsize=10)
s=read("samples.tsv").query("scope=='all' and series=='lab_six' and metric=='mean_logCPM' and region=='full'")
data=[]
for i,(g,mode,label) in enumerate([("up","none","Gain   ·   all"),("up","joint","Gain   ·   matched"),
                                   ("dn","none","Loss   ·   all"),("dn","joint","Loss   ·   matched")]):
    sub=s[(s.contrast==g)&(s.standardize==mode)]
    q=sub.pivot(index=["pair","date"],columns="condition",values="difference")
    d=q.mutant-q.control
    assert len(d)==6 and np.all(np.abs(d)<.32)
    y=.155+(3.5-i)*.17/4
    text(.043,y,label,color=cols[g])
    text(.25,y,f"Mean  {d.mean():+.3f}".replace("-","−"),color=cols[g],weight="bold")
    dots.scatter(d,(3-i)+np.linspace(-.14,.14,6),s=32,facecolor="white",edgecolor=cols[g],linewidth=1.25)
    dots.vlines(d.mean(),(3-i)-.31,(3-i)+.31,colors=cols[g],lw=2.5)
    data.append(q.assign(group=g,standardize=mode,effect=d).reset_index())
write(pd.concat(data),"figure_samples.tsv")
text(.04,.065,"A uses collection-adjusted edgeR, q < .05, with total high-quality autosomal fragment counts as library sizes.",9.2,color=muted)
text(.04,.037,"B matches width, late H2AK119ub density in the normal series, and adult control H3K27ac and H3K27me3 overlap. Matching changes the regions compared.",9.1,color=muted)
for fmt in ["pdf","svg","png"]:
    fig.savefig(HERE/("fixed_regions."+fmt),dpi=200)
plt.close(fig)
print("Plotted six regional odds with associated counts and 24 sample contrasts.")
