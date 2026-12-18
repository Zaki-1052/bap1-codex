# investigations/lineage/figure.py
"""State-resolved normal atlas and Bap1 genotype effects at the same marker sets."""
from profiles import *
from graphics import *
from matplotlib.colors import LinearSegmentedColormap
FIG=ROOT/'figures'
FIG.mkdir(exist_ok=True)
LABELS=['P4–7 progenitor','P4–7 differentiating','P4–7 mature','P14 differentiating','P14 mature','P63 mature']
VIS=[GCP,GCD7,GCM7,GCD14,GCM14,GCM63]
colmap=LinearSegmentedColormap.from_list("activity",['#f3f5f8','#bbd8dc','#528898','#174265'])
SLATE="#506078"

def whiskers(ax,x,mid,low,high,clr,note,style='o',scale=5.3):
    mid,low,high=map(np.array,(mid,low,high))
    ax.errorbar(mid,x,xerr=np.stack([mid-low,high-mid]),color=clr,marker=style,ls="none",
        markersize=scale,capsize=2,lw=1.1,label=note,zorder=5)

def main():
    fig=plt.figure(figsize=(12.2,8.9))
    grid=fig.add_gridspec(2,2,width_ratios=[1,1.1],height_ratios=[1,1],hspace=.56,wspace=.63)
    a,b,c,d=[fig.add_subplot(grid[i,j]) for i in [0,1] for j in [0,1]]
    # Reference stage names are the authors' labels, not assignments to the bulk mutant animals.
    ref=read(OUTL/'external_activity.tsv.gz')
    selected=ref[ref.tag.isin(VIS)&ref.Cell_type.isin(VIS)&ref.Dev_stage.isin(AGE)&(ref.n>=50)].copy()
    count=selected.groupby(['tag','Cell_type']).size()
    assert (count.unstack().loc[VIS,VIS].values==np.array([4,4,4,2,2,2])).all()
    mat=selected.pivot_table(index="tag",columns="Cell_type",values="cpm_per_locus").loc[VIS,VIS]
    assert np.argmax(mat.values,axis=1).tolist()==list(range(6))
    mat.to_csv(OUTL/'external_marker_matrix.tsv',sep='\t')
    n=selected.groupby("tag").loci.first().loc[VIS]
    a.imshow(mat,cmap=colmap,aspect="auto",vmin=0,vmax=13.5)
    for i in range(6):
        for j in range(6):
            v=mat.values[i,j]
            a.text(j,i,f"{v:.1f}",ha='center',va='center',color='white' if v>7.7 else INK,fontsize=8.2)
    a.set_yticks(range(6),[f'{j} ({k:,})' for j,k in zip(LABELS,n)])
    a.set_xticks(range(6),['P4–7\nP','P4–7\nD','P4–7\nM','P14\nD','P14\nM','P63\nM'])
    a.set_xlabel("Normal stages  ·  ATAC counts per million per site",labelpad=9)
    a.tick_params(axis='both',length=0)
    for spine in a.spines.values():spine.set_visible(False)
    panel(a,"A","Reference accessibility peaks at the named state")
    cross=read(OUTL/'chromatin_effects.tsv.gz').query("subset=='primary' and method=='ratio'")
    targets=[(GCM7,GCP),(GCM14,GCM7),(GCM63,GCM14),(GCD14,GCD7)]
    short=['M / P, P4–7','P14 / P4–7, M','P63 / P14, M','P14 / P4–7, D']
    for i,(age,mark,clr,lab) in enumerate([('P12','ac',WT,'P12 H3K27ac'),('adult','ac',KO,'Adult H3K27ac'),('adult','atac',HMC,'Adult ATAC')]):
        g=cross[cross.age.eq(age)&cross.mark.eq(mark)].set_index(["numerator","denominator"]).loc[targets]
        whiskers(b,np.arange(len(short))+.22*(i-1),g.delta,g.lo,g.hi,clr,lab)
    b.set_yticks(range(len(short)),short)
    b.set_ylim(3.6,-.55)
    b.set_xlabel("Mutant − control log₂ signal ratio")
    b.legend(loc='lower center',bbox_to_anchor=(.48,-.43),ncols=3,handletextpad=.2,columnspacing=.5,fontsize=8.5)
    panel(b,"B","The direction depends on the transition")
    for ax in [b,c,d]:
        ax.axvline(0,c=SOFT,ls=':',lw=1.1,zorder=1)
        ax.grid(axis='y',lw=.5,c=GRID,zorder=0)
        ax.tick_params(axis="y",length=0)
    e=read(OUTL/'evoc_effects.tsv.gz').query("subset=='primary' and second=='none'")
    for i,(measure,clr,name) in enumerate([("mc",MC,"5mCG"),("hmc",HMC,"5hmCG"),("sum",INK,"Sum")]):
        h=e[e.zone.eq("core")&e.age.eq("adult")&e.mark.eq(measure)].set_index("first").loc[VIS]
        whiskers(c,np.arange(6)+.235*(i-1),h.delta,h.lo,h.hi,clr,name,scale=4.7)
    c.set_yticks(range(6),[f'{z} ({k:,})' for z,k in zip(LABELS,h.n1)])
    c.set_ylim(5.6,-.54)
    c.set_xlabel("Mutant − control at center (percentage points)")
    c.legend(loc="upper right",ncols=3,fontsize=8.5,handletextpad=.03,columnspacing=.45)
    panel(c,"C","Mature sites gain both modifications in adults")
    m=read(OUTL/"evoc_libraries.tsv.gz").query("subset=='primary' and zone=='core_minus_flank'")
    for i,(age,clr) in enumerate([("P12",WT),("adult",KO)]):
        q=m[m.stage.eq(age)&m.ref_type.isin(VIS)]
        assert len(q)==6*8
        ctrl=q[q.condition=='control'].pivot(index='ref_type',columns='sample_id',values='hmc').sort_index(axis=1)
        mut=q[q.condition=='mutant'].pivot(index='ref_type',columns='sample_id',values='hmc').sort_index(axis=1)
        anchors=e[e.zone.eq('core_minus_flank')&e.age.eq(age)&e.mark.eq('hmc')].set_index('first').loc[VIS]
        resp=mut.loc[VIS].to_numpy()-ctrl.loc[VIS].to_numpy()
        np.testing.assert_allclose(resp.mean(1),anchors.delta,atol=1.e-7)
        # Show the four actual matched-stratum differences for adults. P12 has duplicate sex strata
        # without an explicit matching by suffix, so show only the fitted mean and interval at P12.
        if age=='adult':
            for j in range(6):
                d.scatter(resp[j],j+.16+np.linspace(-.068,.068,4),s=10,fc='white',ec=clr,lw=.65,zorder=4)
        whiskers(d,np.arange(6)+.32*(i-.5),anchors.delta,anchors.lo,anchors.hi,clr,age,style="D",scale=4.6)
    d.legend(loc='upper right',ncols=2,handletextpad=.1,columnspacing=.7,fontsize=8.8)
    d.set_ylim(5.6,-.54)
    d.set_yticks(range(6),LABELS)
    d.set_xlabel("Genotype shift in center − flank 5hmCG (pp)")
    panel(d,"D","A spatial difference emerges with maturation")
    fig.suptitle("Granule-cell regulatory sites differ in their response to Bap1 loss",x=-.012,y=1.005,ha='left',fontsize=15.5,fontweight='bold')
    fig.text(-.012,.957,"Reference sets from Sarropoulos et al. 2021   ·   P = progenitor, D = differentiating, M = mature   ·   Counts in parentheses are loci.",color=SOFT,fontsize=9.3)
    fig.text(-.012,.016,"Model-based 95% intervals across libraries. Open points in D are four adult sex-by-batch differences. Center ±200 bp. Flanks 501–2,000 bp.",fontsize=9,color=SOFT)
    fig.text(-.012,-.008,"Per genotype, H3K27ac used 4 P12 and 5 adult libraries, ATAC used 6 adult libraries, and evoC used 4 per age.  pp = percentage points.",fontsize=9,color=SOFT)
    save(fig,FIG/"states")
if __name__=="__main__":main()
