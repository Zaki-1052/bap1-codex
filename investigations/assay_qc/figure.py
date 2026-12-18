# investigations/assay_qc/figure.py
"""Orthogonal evidence for the genotype-dependent pUC19 discrepancy."""
from common import *
from graphics import *
import shutil
HERE=Path(__file__).resolve().parent
SUS="#fce4b9"

def main():
    d=read(HERE/"em_control_calls.tsv.gz")
    e=read(HERE/"puc19_cg.tsv.gz").query("release=='current'")
    s=read(HERE/"puc19_samples.tsv").query("release=='current'")
    q=read(HERE/"em_mask_samples.tsv")
    y=read(R/"investigations/noncg/results/puc19_summary.tsv")
    assert len(y)==20 and np.array_equal(y.junction20>0,y.genotype=="mut")
    hist=M/"biomodal/non_cg_analysis/comparison"
    shutil.copyfile(hist/"conversion_confound.png",HERE/"previous_regression.png")
    shutil.copyfile(hist/"atlas_comparison.py",HERE/"previous_atlas_comparison.py")
    (HERE/"previous_output_excerpt.txt").write_text("\n".join((hist/"comparison.txt").read_text().splitlines()[295:322])+"\n")
    f=plt.figure(figsize=(11.5,9.6))
    g=f.add_gridspec(3,2,wspace=.29,hspace=.65,bottom=.115,top=.854,left=.08,right=.97)
    f.text(.025,.967,"A short DNA segment distorts two methylation controls",fontsize=17,weight="bold")
    f.text(.025,.937,"pUC19 is unmethylated in evoC and CpG-methylated in EM-seq. Extra reads shift the two estimates in opposite directions.",fontsize=10.4,color=SOFT)
    f.legend(handles=[Line2D([0],[0],marker='o',ls='',color=c,label=t) for t,c in [("Control",WT),("Mutant",KO)]],
             loc="upper left",bbox_to_anchor=(.023,.924),ncol=2,fontsize=10)
    f.text(.295,.896,"Orange shading marks the segment identified by evoC read alignments.",fontsize=9.6)
    a,b,c,dd,u,v=[f.add_subplot(gs) for gs in g]
    panel(a,"A","Apparent 5mCG on unmethylated pUC19")
    panel(b,"B","The mutant reads share two boundaries")
    panel(c,"C","EM-seq coverage at the same sequence")
    panel(dd,"D","EM-seq CpG protection across pUC19")
    panel(u,"E","EM-seq protection by library")
    panel(v,"F","Apparent evoC error by library")
    for ax in [a,c,dd]:
        ax.axvspan(237,309,lw=0,color=SUS,zorder=0)
        ax.set_xlim(-15,2700)
        ax.set_xticks([0,500,1000,1500,2000,2500])
        ax.set_xlabel("pUC19 coordinate (bp)")
    for gt,label,col in [("ctrl","control",WT),("mut","mutant",KO)]:
        called=e[e.condition==label].groupby("puc19_pos0").mc.sum()
        called=called[called>0]
        a.vlines(called.index,0,called.values,color=col,lw=1,alpha=.8)
        a.scatter(called.index,called.values,s=11,color=col,lw=0)
        q1=d[d.genotype==gt].groupby("pos0").agg(rel=("relative_coverage","mean"),rate=("freqC","mean"))
        c.scatter(q1.index,q1.rel,s=8,color=col,alpha=.76,lw=0)
        dd.scatter(q1.index,q1.rate,s=8,color=col,alpha=.76,lw=0)
    a.set_ylabel("5mCG calls (sum, 4 libraries)")
    a.set_ylim(0,a.get_ylim()[1]*1.16)
    a.text(.98,.93,"61 of 87 mutant calls in 72 bp\n0 of 25 control calls",transform=a.transAxes,va="top",ha="right",fontsize=9.4)
    r=read(HERE/"puc19_reads.tsv.gz").query("release=='current' and junction").sort_values(["start","end"])
    assert len(r)==33 and r.condition.eq("mutant").all()
    b.axvspan(237,309,color=SUS,lw=0)
    for j,row in enumerate(r.itertuples()):
        b.plot([row.start-row.left_clip,row.end+row.right_clip],[j,j],lw=1,c="#a3afbc",solid_capstyle="butt")
        b.plot([row.start,row.end],[j,j],lw=1.5,c=KO,solid_capstyle="butt")
    b.set_xticks([140,190,237,309,360,410])
    b.set_yticks([0,8,16,24,32],labels=[1,9,17,25,33])
    b.set_xlabel("Alignment on pUC19 (bp), clipped bases in gray")
    b.set_ylabel("Mutant evoC read")
    b.set_xlim(115,440)
    c.set_ylabel("Depth / library median")
    dd.set_ylabel("Methylated calls (%)")
    dd.set_ylim(0,106)
    dd.text(.98,.16,"Each point averages one strand position\nacross 4 libraries per genotype.",
             ha="right",va="bottom",fontsize=9.1,transform=dd.transAxes)
    for ax,table,field,idfield,groups,xt,yl in [
      (u,q,"rate_pct","sample",["full","remove_dyads","pad_10"],["All 346","330 outside\n8 CpG pairs","326 outside\npadded segment"],"Methylated CpGs (%)"),
      (v,s,"modc_pct","sample_id",["all_sites","exclude_junctions","mask_72bp"],["All reads","Omit 33\njunction reads","Omit 72 bp"],"Apparent modified calls (%)")]:
        for sid,h in table.groupby(idfield):
            select=h.set_index("mask" if ax is u else "filter").loc[groups]
            val=select[field].to_numpy()
            ctrl="ctrl" in sid
            col=WT if ctrl else KO
            x=np.arange(3)+(-.057 if ctrl else .057)
            ax.plot(x,val,c=col,lw=.9,alpha=.64,zorder=2)
            ax.scatter(x,val,c=col,s=30,edgecolor="white",lw=.5,zorder=3)
        ax.set_ylabel(yl)
        ax.set_xlim(-.36,2.38);ax.set_xticks(range(3),xt)
        reference(ax)
    u.set_ylim(77,101);v.set_ylim(.035,.21)
    f.text(.03,.035,"The same junctions appear in 6/6 mutant ATAC and 4/4 mutant H3K27ac libraries, and in 0/10 corresponding controls.",fontsize=10)
    f.text(.03,.011,"Each line in E and F follows one library. The 10 bp extension in E was chosen after inspection. The precise DNA source remains unresolved.",fontsize=9,color=SOFT)
    save(f,HERE/"spike_in")
    regression(s)

def regression(s):
    z=read(HERE/"regression.tsv").query("omitted=='none'")
    f,axs=plt.subplots(2,2,figsize=(9.6,7.1),gridspec_kw=dict(top=.82,bottom=.15,left=.114,right=.97,wspace=.25,hspace=.55))
    f.text(.03,.956,"The previous non-CG correlation depends on 33 reads",fontsize=16,weight="bold")
    f.text(.03,.906,"Each point is an adult evoC library. The fitted lines repeat the original eight-library comparison.",fontsize=10,color=SOFT)
    for i,key in enumerate(["chg","chh"]):
        for j,method in enumerate(["all_sites","exclude_junctions"]):
            ax=axs[i,j]
            rec=z[(z.context==key)&(z["filter"]==method)].iloc[0]
            data=s[s["filter"]==method].copy()
            x=data.modc_pct.to_numpy()
            if j==0:
                x=100*(1-qc_samples().set_index("sample_id").loc[data.sample_id,"dqs_puc19_modc_specificity"].to_numpy())
            obs=data[key+"_pct"].to_numpy()
            fit=rec.intercept+rec.slope*np.array([min(x),max(x)])
            ax.plot([min(x),max(x)],fit,c=SOFT,lw=1.4)
            assert abs(np.corrcoef(x,obs)[0,1]**2-rec.r2)<1e-7
            for gt in ["control","mutant"]:
                ix=data.condition.eq(gt)
                ax.scatter(x[ix],obs[ix],s=46,color=COLORS[gt],edgecolor="white",lw=.7,zorder=4,label=gt.capitalize())
            if i==0 and j==1:ax.legend(loc="upper right")
            title="Original control" if j==0 else "After removing junction reads"
            panel(ax,"ABCD"[2*i+j],title)
            ax.set_xlim(.045,.208)
            ax.set_xticks([.05,.10,.15,.20])
            if i: ax.set_xlabel("pUC19 modified calls (%)")
            if not j:ax.set_ylabel("Autosomal "+key.upper()+" signal (%)")
            ax.set_ylim((.60,.697) if i==0 else (.837,.928))
            ax.text(.97,.05,f"R² = {rec.r2:.3f}",transform=ax.transAxes,ha="right",fontsize=10,color=INK)
            reference(ax)
    f.text(.033,.025,"Only the spike-in calculation changes. This comparison cannot certify the genomic non-CG calls.",fontsize=10,color=SOFT)
    save(f,HERE/"regression_check")

if __name__=="__main__":
    main()
