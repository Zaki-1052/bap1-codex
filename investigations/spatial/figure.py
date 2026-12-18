# investigations/spatial/figure.py
"""Methylation profiles and sample-resolved contrasts at ATAC peak losses and gains."""
from common import *
from graphics import *
from matplotlib.patches import Patch
from matplotlib.ticker import MultipleLocator

HERE=Path(__file__).resolve().parent
DIR=HERE/"results"
FIG=HERE/"figures"
CORE="#fbedcf"; FLANK="#e8eef3"
keys=[("loss","Less accessible",3782),("gain","More accessible",8266)]
def decorate(ax):
    for start,stop,c in [(-.2,.2,CORE),(-2,-.5,FLANK),(.5,2,FLANK)]:
        ax.axvspan(start,stop,color=c,lw=0,zorder=-1)
    ax.set_xticks([-2,-1,0,1,2])
    ax.set_xlim(-2.4,2.4)

def main():
    prof=read(DIR/"atac_profiles.tsv.gz")
    z=read(DIR/"paired_estimates.tsv").query("assay=='atac' and subset=='primary' and effect=='adult'")
    libs=read(DIR/"paired_libraries.tsv").query("assay=='atac' and subset=='primary' and mark=='hmc'")
    f=plt.figure(figsize=(10.8,10.6))
    gr=f.add_gridspec(3,2,left=.085,right=.98,top=.85,bottom=.112,wspace=.265,hspace=.53,height_ratios=[1,1.05,.93])
    f.text(.025,.974,"5hmCG changes in opposite directions at the center and flanks",fontsize=16.7,weight="bold",ha="left")
    f.text(.025,.945,"Adult Bap1 mutant minus control at sites with altered chromatin accessibility in cerebellum",fontsize=11,color=SOFT)
    h=[Patch(color=CORE,label="Center   ±200 bp"),Patch(color=FLANK,label="Flanks   0.5–2 kb on each side"),
       Line2D([0],[0],color=WT,label="Control"),Line2D([0],[0],color=KO,label="Mutant")]
    f.legend(handles=h,loc="upper left",bbox_to_anchor=(.025,.932),ncols=4,fontsize=10,columnspacing=2.1)
    for col,(label,title,n) in enumerate(keys):
        p=prof.query("group==@label and subset=='primary' and unit=='peak'")
        a=f.add_subplot(gr[0,col]);b=f.add_subplot(gr[1,col])
        decorate(a);decorate(b)
        hs=p[p.mark=="hmc"]
        for name,color in [("adult_ctrl",WT),("adult_mut",KO)]:
            a.plot(hs.distance/1000,hs[name],color=color,lw=2.1)
        a.set_ylim(0,34)
        a.yaxis.set_major_locator(MultipleLocator(10))
        panel(a,"AB"[col],f"{title} in mutant  ·  {n:,} ATAC peaks")
        if not col:a.set_ylabel("5hmCG (% of CG calls)")
        zero(b)
        for k in ["sum","mc","hmc"]:
            x=p[p.mark==k]
            b.plot(x.distance/1000,x.delta,color=COLORS[k],lw=2 if k!="sum" else 1.4,ls="-" if k!="sum" else (0,(3,2)))
            b.fill_between(x.distance/1000,x.lo,x.hi,color=COLORS[k],alpha=.10,lw=0)
        if not col:
            b.set_ylabel("Mutant − control (pp)")
            b.set_ylim(-4.6,15.3)
            b.set_yticks([-4,0,4,8,12])
            b.legend(handles=[Line2D([0],[0],color=c,label=t,ls=ls,lw=1.9) for t,c,ls in
                        [("5mCG",MC,"-"),("5hmCG",HMC,"-"),("Sum",TOTAL,"--")]],loc="upper left",borderaxespad=.2)
        else:
            b.set_ylim(-4.05,2.6)
            b.set_yticks([-4,-2,0,2])
        panel(b,"CD"[col],"Change at each position" if col==0 else "Change at each position  ·  closer scale")
        b.set_xlabel("Distance from ATAC summit (kb)")
        row=z[(z.group==label)&(z.mark=="hmc")]
        assert (row.n==n).all()
        c=f.add_subplot(gr[2,col])
        panel(c,"EF"[col],"5hmCG across the same peak set")
        reference(c)
        for k,region in enumerate(["core","flank"]):
            d=libs[(libs.group==label)&(libs.region==region)]
            rec=row[row.region==region].iloc[0]
            mx=0
            for j,gt in enumerate(["control","mutant"]):
                v=d[(d.stage=="adult")&(d.condition==gt)].value
                assert len(v)==4 and np.isclose(v.mean(),rec.adult_ctrl if j==0 else rec.adult_mut)
                loc=k+(-.17 if j==0 else .17)
                groups_with_mean(c,loc,v,COLORS[gt],jit=.105,size=34)
                mx=max(mx,v.max())
            c.text(k,mx+2.1,f"{rec.delta:+.2f} pp",ha="center",fontsize=10,weight="bold")
        c.set_xlim(-.48,1.48);c.set_ylim(0,32)
        c.set_xticks([0,1],["Center","Flanks"])
        c.set_yticks([0,10,20,30])
        if not col:c.set_ylabel("Adult 5hmCG (%)")
        c.spines["bottom"].set_color(GRID)
    f.text(.025,.052,"Dots show individual evoC libraries (4 per genotype). Lines in C and D show changes in percentage points (pp).",fontsize=9.5)
    f.text(.025,.029,"Profiles use 100 bp bins and common CpGs. Shading shows pointwise 95% intervals. The sum excludes unclassified modified calls.",fontsize=9,color=SOFT)
    save(f,FIG/"paired_profiles")

    f=plt.figure(figsize=(11.2,6.8))
    g=f.add_gridspec(2,3,top=.812,left=.082,right=.976,bottom=.17,wspace=.31,hspace=.48)
    tab=read(DIR/"paired_libraries.tsv").query("assay=='atac' and subset=='primary'")
    f.text(.023,.956,"A closing element can gain both 5mCG and 5hmCG at its center",fontsize=16.6,weight="bold")
    f.text(.023,.904,"The same 3,782 adult ATAC losses at both stages  ·  four evoC libraries per genotype and stage",fontsize=11,color=SOFT)
    for i,zone in enumerate(["core","flank"]):
        for j,k in enumerate(["mc","hmc","sum"]):
            ax=f.add_subplot(g[i,j]);reference(ax)
            panel(ax,"ABCDEF"[i*3+j],("Center" if i==0 else "Flanks")+"   ·   "+LABEL[k])
            a=tab.query("group=='loss' and region==@zone and mark==@k")
            coordinates=[(0,"P12"),(1,"adult")]
            bounds=[]
            for ix,gt in enumerate(["control","mutant"]):
                ys=[]
                for loc,age in coordinates:
                    y=a[(a.condition==gt)&(a.stage==age)].value
                    assert len(y)==4
                    groups_with_mean(ax,loc+.30*(ix-.5),y,COLORS[gt],jit=.085,size=34)
                    bounds.extend(y);ys.append(y.mean())
                ax.plot([-.15+ix*.30,.85+ix*.30],ys,lw=1.25,color=COLORS[gt],alpha=.72,zorder=1)
            ax.set_xticks([0,1],["P12","Adult"])
            ax.set_xlim(-.45,1.45)
            l,u=min(bounds),max(bounds)
            ax.set_ylim(max(0,l-.16*(u-l)),u+.19*(u-l))
            if j==0:ax.set_ylabel("% of CG calls")
    hs=[Line2D([0],[0],marker='o',color=c,label=g) for g,c in [("Control",WT),("Mutant",KO)]]
    f.legend(handles=hs,loc="lower left",bbox_to_anchor=(.068,.045),ncols=2,fontsize=10.5)
    f.text(.382,.08,"Lines connect group means. The animals differ across stages.",color=INK,fontsize=9.8)
    f.text(.023,.022,"P12 and adult libraries used different processing versions. Center, ±200 bp. Flanks, 0.5–2 kb on either side. Axis ranges differ by panel.",fontsize=9.2,color=SOFT)
    save(f,FIG/"development")

if __name__=="__main__":
    main()
