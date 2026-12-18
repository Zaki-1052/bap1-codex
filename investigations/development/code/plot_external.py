# investigations/development/code/plot_external.py
"""Developmental specificity of WT-referenced chromatin changes in the Ferguson Lab data."""
from common import *
from graphics import *
from matplotlib.ticker import MultipleLocator

HERE=Path(__file__).resolve().parents[1]
TAB=HERE/"results"
VIOLET="#745688";OCEAN="#287384"
def main():
    d=read(TAB/"frank_tracks.tsv.gz")
    z=read(TAB/"frank_contrasts.tsv.gz")
    cg=read(TAB/"frank_CG.tsv.gz")
    s=read(TAB/"ac_sensitivity.tsv")
    f=plt.figure(figsize=(11.35,9.1))
    grid=f.add_gridspec(2,2,left=.087,right=.972,top=.832,bottom=.141,hspace=.44,wspace=.37)
    a,b,c,k=[f.add_subplot(gs) for gs in grid]
    f.text(.022,.964,"Bap1 mutants distinguish early and late regulatory sites less strongly",weight="bold",fontsize=15.4)
    f.text(.022,.927,"Independent mouse cerebellum data defined 4,986 early and 5,524 late distal sites by H3K27ac detection at P7 and P60.",fontsize=10.35,color=SOFT)
    f.text(.022,.893,"The measurements below come from the Ferguson Lab cohorts. Site selection used no Bap1 or DNA methylation data.",fontsize=10.35,color=SOFT)
    panel(a,"A","H3K27ac preference within each library")
    panel(b,"B","Mutant change in H3K27ac preference")
    panel(c,"C","5hmCG in adults at the same sites")
    panel(k,"D","5hmCG contrast across the two ages")
    reference(a);zero(a)
    h=d.query("subset=='AC' and window=='near' and method=='log2_ratio' and track.str.contains('_ac_')",engine="python")
    for j,(gt,col) in enumerate([("ctrl",WT),("mut",KO)]):
        for i,stage in enumerate(["P12","adult"]):
            p=h[h.track.str.startswith(stage+"_ac_"+gt)].value
            q=z.query("subset=='AC' and method=='log2_ratio' and mark=='ac' and stage==@stage and window=='near'").iloc[0]
            assert np.isclose(p.mean(),q["wt" if j==0 else "mut"])
            groups_with_mean(a,i+(-.175 if not j else .175),p,col,.126,39)
            a.text(i+(-.175 if not j else .175),p.max()+.22,f"{p.mean():+.2f}",ha="center",fontsize=9.4,weight="bold",color=col)
    a.set_ylim(-1.65,3.74)
    a.set_xlim(-.45,1.45);a.set_xticks([0,1],["P12","Adult"])
    a.set_ylabel("log₂ (late-site / early-site mean signal)")
    points_legend(a,[("Control",WT),("Mutant",KO)],loc="upper left",columns=1)
    b.axvline(0,color=SOFT,lw=.9,ls=(0,(3,3)))
    choices=[("AC","All distal"),("AC_bothDHS","DHS at both ages"),("AC_noZic","No Zic detected"),("AC_noCTCF","No CTCF*")]
    for j,(stage,clr) in enumerate([("P12",VIOLET),("adult",OCEAN)]):
        q=z.query("method=='log2_ratio' and mark=='ac' and stage==@stage and window=='near'").set_index("subset")
        for i,(label,_) in enumerate(choices):
            r=q.loc[label]
            y=3-i+(.135 if not j else -.135)
            b.plot([r.lo,r.hi],[y]*2,c=clr,lw=1.6)
            b.scatter(r.delta,y,c=clr,s=42,edgecolor="white",lw=.6,zorder=4)
    b.set_yticks(range(3,-1,-1),[label for _,label in choices],fontsize=8.6)
    b.set_ylim(-.5,3.8);b.set_xlim(-1,.8)
    b.set_xlabel("Mutant − control (log₂ ratio)")
    points_legend(b,[("P12",VIOLET),("Adult",OCEAN)],loc="upper left",columns=2,fontsize=8.7)
    reference(c);zero(c)
    for i,group in enumerate(["early","late"]):
        for j,(zone,clr) in enumerate([("core_matched","#bf6d00"),("flank_matched","#4e6c86")]):
            x=cg[(cg.subset=="AC")&(cg.stage=="adult")&(cg.region==zone)&(cg.mark=="hmc")&(cg["class"]==group)].iloc[0]
            loc=i+(-.16 if j==0 else .16)
            c.plot([loc]*2,[x.lo,x.hi],c=clr,lw=1.9)
            c.scatter(loc,x.delta,color=clr,edgecolor="white",s=48,zorder=4)
            c.text(loc,x.hi+.22,f"{x.delta:+.2f}",ha="center",weight="bold",color=clr)
    c.set_ylim(-3.15,3.3)
    c.set_xlim(-.46,1.46);c.set_xticks([0,1],["Early sites\nn = 4,896","Late sites\nn = 5,364"])
    c.set_ylabel("5hmCG, mutant − control (pp)")
    points_legend(c,[("Center","#bf6d00"),("Flanks","#4e6c86")],loc="upper left")
    e=read(TAB/"frank_CG_libraries.tsv.gz")
    l=e.query("subset=='AC' and region=='core_minus_flank' and mark=='hmc'")
    delta=l.pivot(index="sample",columns="class",values="value")
    delta["contrast"]=delta.late-delta.early
    reference(k);zero(k)
    for j,(gt,col) in enumerate([("ctrl",WT),("mut",KO)]):
        for i,stage in enumerate(["P12","adult"]):
            val=delta.loc[delta.index.str.contains(gt)&(delta.index.str.contains("P12")==bool(i==0)),"contrast"]
            assert len(val)==4
            groups_with_mean(k,i+(-.18 if not j else .18),val,col,.12,41)
    k.set_xticks([0,1],["P12","Adult"]);k.set_xlim(-.5,1.5)
    k.set_ylabel("Late minus early sites (pp)\nfor center − flanks")
    points_legend(k,[("Control",WT),("Mutant",KO)],loc="lower left")
    f.text(.027,.057,"A and D show individual libraries. B and C show 95% model intervals. The center is ±200 bp. Flanks span 0.5–2 kb. pp = percentage points.",fontsize=9.25)
    f.text(.027,.031,"DHS = DNase hypersensitive site. *No overlapping CTCF reference peak or motif. External data from Frank et al. (GSE60731).",fontsize=9.25,color=SOFT)
    save(f,HERE/"figures"/"time_specificity")

if __name__=="__main__":
    main()
