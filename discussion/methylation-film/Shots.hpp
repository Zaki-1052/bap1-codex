// discussion/methylation-film/Shots.hpp
#pragma once
#include "Choreography.hpp"
#include <sstream>
struct Card {
    std::string type,title,body,lower,foot;
    V col;
};
static const Card cards[]={
    {"FERGUSON LAB    /    MOUSE CEREBELLUM","DNA methylation\nafter BAP1 loss",
     "Why do two kinds of regulatory\nsite respond in opposite ways?","","A working model of neuronal maturation",gold},
    {"WT    /    NORMAL TURNOVER","BAP1 removes\nubiquitin",
     "PRC1 adds one ubiquitin to\nlysine 119 of histone H2A.\nBAP1 removes that mark.","H2AK119ub","DNA wraps around a histone octamer.",mint},
    {"Bap1 KO    /    OBSERVED","A shift toward\nactive elements",
     "By postnatal day 12, H2AK119ub\nis relatively enriched at normally\nactive sites in mutant tissue.","+0.754 log₂","Adult KO / WT in both matched groups",gold},
    {"MOLECULAR MODEL    /    RECRUITMENT","Binding is only\nthe first step",
     "DNMT3A1 can recognize the\nubiquitinated nucleosome through\nits UDR. Will it methylate DNA\nonce it arrives?","Two possibilities","We have not measured this occupancy.",lilac},
    {"MODEL A    /    H3K4me3 + RING1B GAIN","An open center can\nresist methylation",
     "H3K4me3 may hinder engagement\nby the ADD domain. A bound\nfactor could also shield DNA\nfrom the catalytic domain.","−7.52 points","Adult modified CG at the center  ·  KO − WT",cyan},
    {"MODEL B    /    H3K27ac LOSS","DNA may become\neasier to reach",
     "If regulatory factors leave,\nDNMT3A1 could reach the DNA.\nRecognition of H3K36me2 by\nPWWP may favor catalysis.","+7.29 points","Adult modified CG at the center  ·  KO − WT",pink},
    {},
    {"CHEMISTRY    /    A COMPETING ROUTE","What happens\nto the methyl group?",
     "DNMTs add a methyl group at C5.\nTET enzymes can oxidize it to a\nhydroxymethyl group, then\noxidize it further.","5mC   →   5hmC","Slower oxidation could leave more 5mC.",aqua},
    {},
    {"RECOMBINANT PROBE    /    OBSERVED","What did the assay\nactually detect?",
     "Of 7,518 adult windows with\nstronger MeCP2–GST signal,\n7,395 also had more protected\nCAC in the mutant.","98.4%","Native MeCP2 occupancy is still unknown.",cyan},
    {"READER MODEL    /    H3K27ac LOSS","More sites for\nMeCP2 to read?",
     "MeCP2 recognizes methylated\nCG and CAC. At H3K27ac-loss\ncenters, both signals rise.","+8.75    5mCG\n+4.27    protected CAC","Adult KO − WT, percentage points",mint},
    {"POSSIBLE FEEDBACK    /    MODEL B","A bridge to histone\ndeacetylation",
     "DNA-bound MeCP2 can recruit\nthe NCoR/SMRT complex. Its\nHDAC3 subunit could remove\nacetyl groups from histones.","H3K27ac ↓","Proposed route to the observed loss",pink},
    {"POSSIBLE CONSEQUENCE","Less transcription?",
     "Loss of enhancer activity could\nreduce transcription of a target\ngene. The order could also run\nthe other way.","Activity first?","Less activity could permit methylation.",mint},
    {}
};
inline void block(Pen& p,const std::string& s,double x,double y,double size,double dy,V color,int style,double width,double a=1){
    std::istringstream input(s);std::string l;
    while(std::getline(input,l)){p.text(l,x,y,size,color,style,0,width,a);y+=dy;}
}
inline void callout(Pen &p,Track l,double fade) {
    if(l.p.x<728||l.p.x>1906||l.p.y<40||l.p.y>1020)return;
    double x=l.x,y=l.y,amount=fade*l.amount;
    double length=std::min(353.,17.3*l.name.size()+40);
    double ex=l.p.x,ey=l.p.y;
    double a=p.alpha;p.alpha*=amount;
    p.line(x,y+9,ex,ey,4.2,{.01,.03,.06},.86);
    p.line(x,y+9,ex,ey,1.7,l.color,.93);
    p.disk(ex,ey,7.5,{.01,.03,.06},.93);p.disk(ex,ey,4.7,l.color);
    p.rect(x-length*.5,y-30,length,55,{.017,.045,.083},.9);
    p.text(l.name,x,y+8,29,l.color,1,.5,length-15);
    p.alpha=a;
}
inline void caption(Pen& p,Stage& s,Beat b) {
    Card c=cards[b.id];
    double entrance=step(.1,.93,b.t);
    double sub=step(.55,1.52,b.t);
    double result=step(b.id==0?1.3:2.35,b.id==0?2.2:3.35,b.t);
    double dy=18*(1-entrance);
    for(auto &l:s.labels)callout(p,l,sub);
    p.line(86,122,151,122,4,c.col,entrance);
    p.text(c.type,174,131,24,c.col,2,0,616,entrance);
    double titleY=b.id==0?389:307;
    block(p,c.title,84,titleY+dy,b.id==0?86:69,b.id==0?94:78,white,1,b.id==0?726:640,entrance);
    double bodyY=b.id==0?592:489;
    block(p,c.body,87,bodyY+dy,36,49,ink,0,605,sub);
    if(b.id==10){
        block(p,c.lower,87,722,37,53,red,1,618,result);
        p.text(c.foot,87,837,28,white,0,0,628,result);
        p.text("EM-seq combines 5mC and 5hmC at CAC.",87,909,26,ink,0,0,630,result);
    }else{
        p.text(c.lower,85,802,52,c.col,1,0,627,result);
        p.text(c.foot,87,865,29,b.id==0?gold:ink,0,0,630,result);
    }
    if(b.id==2)p.text("Selected for similar relative gains in both groups.",87,912,26,ink,0,0,649,result);
    if(b.id==11)p.text("Recruitment is untested in these mice.",87,918,27,gold,1,0,657,result);
    if(b.id==0)p.text("Math1-Cre   ·   Granule-enriched cerebellar nuclei",87,917,26,ink,0,0,703,result);
}
// Data are rounded for display only. Source columns and full values are in the local matched table.
inline void matched(Pen& p,Beat b) {
    p.text("ADULT CEREBELLUM     /     evoC",94,106,27,aqua,2);
    p.text("Similar H2AK119ub gains, opposite DNA changes",90,204,64,white,1,0,1745);
    p.text("Mean percentage of CGs modified in selected 500 bp centers",94,267,34,ink);
    p.rect(1390,242,33,24,red);p.text("5mCG",1440,266,31,white,1);
    p.rect(1615,242,33,24,aqua);p.text("5hmCG",1664,266,31,white,1);
    p.line(957,342,957,885,2,ink,.27);
    p.text("5hmCG is lower in both groups. The 5mCG change goes in opposite directions.",94,326,31,gold,1,0,1700,step(5.3,6.5,b.t));
    const double m[4]={40.37719,49.13053,40.70059,35.44392},h[4]={23.71319,22.25041,22.76397,20.52530};
    const char *val[4]={"64.25%","71.54%","63.63%","56.11%"};
    for(int i=0;i<2;i++){
        V col=i?pink:cyan;double x=i?1030:98;
        p.text(i?"B   H3K27ac loss":"A   H3K4me3 and RING1B gain",x,410,42,col,1,0,787);
        for(int j=0;j<2;j++) {
            int k=(1-i)*2+j;
            double y=483+119*j,f=step(.75+1.3*j,2.56+1.3*j,b.t);
            p.text(j?"KO":"WT",x,y+43,34,white,1);
            p.rect(x+89,y,565,57,ink,.12);
            p.rect(x+89,y,m[k]*5.65*f,57,red);
            p.rect(x+89+m[k]*5.65*f,y,h[k]*5.65*f,57,aqua);
            p.text(val[k],x+790,y+43,37,white,1,1,140,step(2.+1.3*j,2.62+1.3*j,b.t));
        }
        double a=step(3.86,4.74,b.t);
        p.text(i?"+7.29 points":"−7.52 points",x,790,61,col,1,0,780,a);
        p.text(i?"Flanks   +2.88 points":"Flanks   +1.24 points",x,862,34,ink,0,0,705,a);
    }
    p.text("KO − WT in percentage points   ·   Flanks 3–12.5 kb away   ·   Four pools of three mice per genotype",96,981,29,ink,0,0,1720);
}
inline void maturation(Pen& p,Beat b) {
    p.text("ANOTHER COMPARISON     /     NORMAL H3K27ac",97,112,27,aqua,2);
    p.text("A smaller decline can leave more 5mCG in adult mutants",91,224,62,white,1,0,1740);
    p.text("Highest fifth of 5 kb intervals within each of 584 genes rich in normal H3K27ac",96,300,34,ink);
    double f=step(.9,4.1,b.t);
    double l=487,r=1229;
    auto y=[](double amount){return 417.+(55.-amount)*20.;};
    for(double x:{l,r})p.line(x,409,x,861,1.7,ink,.5);
    p.text("P12",l,382,31,ink,1,.5);p.text("Adult",r,382,31,ink,1,.5);
    p.text("53.77%   WT",417,422,38,cyan,1,1);
    p.text("53.70%   KO",417,497,38,red,1,1);
    for(int j=0;j<2;j++){
        double a=y(j?53.70:53.77),z=y(j?40.14:34.74);V c=j?red:cyan;
        p.line(l,a,l+(r-l)*f,a+(z-a)*f,7,c);
        p.disk(l,a,j?6:13,c); p.disk(l+(r-l)*f,a+(z-a)*f,12,c);
        p.text(j?"40.14%   KO":"34.74%   WT",1290,z+14,44,c,1,0,500,step(3.6,4.1,b.t));
    }
    p.text("5mCG as a percentage of all CGs   ·   Separate age cohorts   ·   Four evoC pools per genotype per age",96,970,29,ink,0,0,1730);
}
inline void conclusion(Pen& p,Beat b){
    p.text("A TEST OF THE READER MODEL",962,184,28,pink,2,.5);
    p.text("If MeCP2 could no longer recruit NCoR,",960,345,68,white,1,.5,1728);
    p.text("would acetylation recover",960,436,68,white,1,.5,1728);
    p.text("even if DNA stayed methylated?",960,527,68,gold,1,.5,1728);
    double a=step(2.8,3.75,b.t);
    p.line(816,630,1104,630,3,pink,a);
    p.text("The recombinant probe cannot establish endogenous MeCP2 binding,",960,741,36,ink,0,.5,1700,a);
    p.text("HDAC3 recruitment or the order of these events.",960,795,36,ink,0,.5,1700,a);
    p.text("FERGUSON LAB     /     BAP1 IN THE DEVELOPING CEREBELLUM",960,953,23,cyan,2,.5,1630,a);
}
inline void shot(Renderer& r,double t) {
    Beat b(t); Stage s;s.balls.reserve(40000);s.time=t;s.make(b);
    r.render(s,b.fade);
    Pen p{r.cg,b.fade};
    if(b.id==6)matched(p,b);
    else if(b.id==8)maturation(p,b);
    else if(b.id==13)conclusion(p,b);
    else caption(p,s,b);
}
