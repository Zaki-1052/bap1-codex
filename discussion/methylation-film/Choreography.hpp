// discussion/methylation-film/Choreography.hpp
#pragma once
#include "Molecules.hpp"
constexpr int duration=142;
constexpr int cut[]={0,7,16,25,35,46,57,69,80,89,99,110,122,131,duration};
struct Beat {
    int id;
    double start,end,t,u,fade;
    explicit Beat(double seconds){
        id=int(std::upper_bound(std::begin(cut),std::end(cut),seconds)-cut)-1;
        start=cut[id];end=cut[id+1];t=seconds-start;u=t/(end-start);
        fade=step(0,id==0?.85:.42,t)*(1-step(end-start-(end==duration?1.1:.38),end-start,t));
    }
};
const V anchor{3.15,1.12,1.87},dockUb{4.35,1.50,2.75};
const V acetyl{4.55,1.18,4.21}, mark{8.16,-.98,4.34};
struct Track {V p;double x,y;std::string name;V color;double amount;};
struct Stage:Scene{
    std::vector<Track> labels;
    void label(V pos,double x,double y,std::string text,V c,double amt=1){
        if(amt>.001)labels.push_back({project(pos),x,y,text,c,amt});
    }
    void lens(V subject,double dz=20){focus=project(subject).z+dz;}
    void chromatin(){octamer();dna(-205,109);}
    void tailUb(V p,double lift=0){
        ribbon({1.6,1.1,1.25},anchor,.12,cyan,120);
        if(lift<.5)ribbon(anchor,p,-.12,gold,5,.125);
        protein(p,{1.06,1.19,1.14},gold,36,.06*sin(time)+lift*.34,.10);
    }
    void looseDNA(int bp,double phase=0){dna(-90,bp,true,phase);}
    void sequenceMarks(){
        for(int i:{9,17,27,32,52,69}){
            V n=radial(i,false,0.);
            methyl(centerline(i,false)+n*.57,n,.90,i==9||i==32);
        }
    }
    void opening(Beat b) {
        double ease=step(.02,.94,b.u);
        target={10.4-8.4*ease,-2.54+2.54*ease,4.-2.6*ease};
        scale=200-119*ease;pitch=.14+.32*b.u;
        yaw=-.88+.55*b.u;roll=.34-.26*b.u;
        sx=1360;sy=521;chromatin();tailUb(dockUb);
        lens(mix({10.4,-2.54,4.7},dockUb,ease),32);
        aperture=.48;
    }
    void turnover(Beat b) {
        bool wt=b.id==1;
        target={2.1,.3,1.9};sx=1287;sy=563;
        pitch=.32-.16*b.u;yaw=-.18+.43*b.u;roll=.04-.12*b.u;
        scale=wt?73.+13*b.u:84.-11*b.u;
        double cleavage=wt?step(3.1,7.2,b.t):0.;
        V ub=dockUb+V{2.3*cleavage,2.40*cleavage,-.13*cleavage};
        chromatin();tailUb(ub,wt&&b.t>=3.1?1+cleavage:0);
        if(wt){
            double arrival=1-step(.15,2.95,b.t);
            V bap=V{2.96,3.40,1.48}+V{2.,6.,-3.}*arrival+V{-1.1,1.1,-1.7}*cleavage;
            protein(bap,{1.84,1.55,1.59},mint,150,arrival+.2*cleavage);
            protein(bap+V{-.99,-.98,.83},{1.06,1.03,.86},mint*.83,19);
            protein(bap+V{.87,-.84,.66},{.58,.69,.52},mint,92);
            label(bap,1026,164,"BAP1",mint,step(.95,2.4,b.t));
            label(ub,1658,292,"Ubiquitin",gold,1-step(3.3,4.6,b.t));
            label(anchor,1543,794,"H2A · K119",cyan,step(3.65,5.,b.t));
        }else {
            label(ub,1670,218,"H2AK119ub",gold);
            label({0,-2.32,4.12},1058,866,"DNA",cyan);
        }
        lens(dockUb,50);aperture=.42;
    }
    // Domain movement is a testable proposal, not a molecular dynamics fit.
    void enzyme(Beat b) {
        bool close=b.id==3, kr=b.id==4, ac=b.id==5;
        double arrive=close?step(.5,5.,b.t):1.;
        double reach=ac?step(2.6,6.65,b.t):0.;
        target={7.5,0,3.};sx=1307;sy=552;
        scale=close?56.+8*b.u:63.+2*b.u;
        pitch=.10+.10*b.u;yaw=(close?-.23:.15)+(close?.38:-.25)*b.u;roll=.055-.09*b.u;
        chromatin();tailUb(dockUb);sequenceMarks();
        double flex=.085*sin(1.7*time);
        V shift=V{2.6,6.5,-.55}*(1-arrive);
        V udr=V{5.84,1.91,2.97}+shift;
        V pwwp=V{7.77,2.62+flex,3.44}+shift;
        V add=V{10.13,2.17+flex,4.24}+shift;
        V cat=V{12.76,1.68-.97*reach+flex,4.38}+shift;
        ribbon(udr,pwwp,.33,lilac,16);ribbon(pwwp,add,-.37,lilac,5);ribbon(add,cat,.37,lilac,4);
        protein(udr,{.86,.94,1.02},lilac,34,.1*flex);
        protein(pwwp,{1.35,1.32,1.19},violet,53,.2+.3*flex);
        protein(add,{1.29,1.22,1.44},rgb(0xC6A1FF),15,.43);
        protein(cat,{1.98,1.63,1.63},violet,14,-.3*reach+.05);
        protein(cat+V{-.66,-1.07,-.47},{.94,.98,1.10},lilac*.91,401,.29);
        protein(cat+V{.94,-.75,.72},{1.12,.91,.85},violet*1.12,113,.24);
        if(close){
            label(dockUb,931,194,"H2AK119ub",gold);
            label(udr,1151,840,"UDR",lilac,step(3.5,5.,b.t));
            label(cat,1630,206,"Catalytic domain",lilac,step(4.1,5.4,b.t));
        }
        if(kr||ac){
            V h3=kr?V{9.66,.04,4.95}:V{7.76,.94,3.65};
            ribbon({1.80,1.2,2.10},h3,-.74,rgb(0xB7CDDC),887,.13);
            for(int j=0;j<(kr?3:2);j++){
                V q=h3+V{(j-.8)*.32,.27+.18*(j==1),.18};
                bond(h3,q,.07,pink);sphere(q,.195,kr?pink:gold,.39);
            }
        double depart=ac?step(1.2,4.9,b.t):0.;
            V factor=V{12.21,-1.05,4.92}+V{3.7,3.6,9.}*depart;
            double size=1.-step(.79,1.,depart);
            protein(factor,V{1.48,.87,.95}*size,mint,84,.45+depart);
            if(kr){
                // A PRC1 component and the reader are shown in the same region.
                V ring{1.46,3.12,1.26};
                protein(ring,{1.68,1.53,1.7},pink,31,.15);
                label(ring,884,173,"RING1B",pink);
                label(h3,1284,865,"H3K4me3",pink);
                label(add,1496,170,"ADD",lilac);
                label(factor,1690,777,"Bound factor?",mint);
            }else{
                label(factor,1650,786,"Factor release?",mint,1-step(1.6,2.8,b.t));
                label(h3,1047,841,"H3K36me2?",gold,step(1.9,3.4,b.t));
                label(pwwp,1330,166,"PWWP",lilac,step(1.65,2.94,b.t));
                V normal=radial(35,false,0);
                V site=centerline(35,false)+normal*.63;
                methyl(site,normal,step(5.87,6.78,b.t));
                label(site+normal*.51,1661,855,"5mC",red,step(6.48,7.27,b.t));
            }
        }
        lens(kr?V{9.66,.04,4.95}:mix(udr,cat,.5),32);
        aperture=.57;
    }
    void background(Beat b) {
        target={0.,0.,2.4};scale=83;pitch=.31;yaw=.29*b.u;roll=-.38+.19*b.u;
        dim=0;chart=.887;aperture=1.6;
        sx=964;sy=560;chromatin();tailUb(dockUb);
    }
    void oxidation(Beat b) {
        // Focus on the C5 substituent of a cytosine attached to DNA.
        target={0,.8,0};sx=1316;sy=537;scale=220-32*b.u;
        yaw=-.33+.71*b.u;pitch=.19-.12*b.u;roll=.16-.25*b.u;
        double phase=.7*sin(.95*b.u);
        for(int i=-55;i<=55;i++) {
            V p=V{i*.34,-.89,-2.42};
            V a=radial(i,true,phase),d=radial(i,true,phase+2.48);
            sphere(p+a,.17,rgb(0x678EB1));sphere(p+d,.17,rgb(0x497BB2));
            if(i<55)for(double ph:{phase,phase+2.48})bond(p+radial(i,true,ph),p+V{.34,0,0}+radial(i+1,true,ph),.07,cyan);
            bond(p+a*.89,p+d*.89,.096,ink*.62);
        }
        V carbon=rgb(0xABC6D4),oxygen=rgb(0xFA6261),nitrogen=rgb(0x508AFF);
        V cp={-.36,.91,.15};
        auto ring=[&](int j){
            double a=-circlePi*.5-j*circlePi/3;return cp+V{.78*cos(a),.78*sin(a),0};};
        auto link=[&](V a,V v,V c,double r){
            bond(a,v,.083,ink*.88); sphere(v,r,c);};
        ribbon(V{0.,-.89,-2.42}+radial(0,true,phase),ring(0),-.35,cyan,23,.13);
        for(int j=0;j<6;j++)link(ring(j),ring(j+1),(j==5||j==1)?nitrogen:carbon,.236);
        for(int j:{2,4})bond(mix(ring(j),cp,.24),mix(ring(j+1),cp,.24),.053,ink);
        V co=ring(1)+V{-.65,-.375,0};
        link(ring(1),co,oxygen,.234);bond(ring(1)+V{0,.151,0},co+V{0,.151,0},.05,ink);
        V am=ring(3)+V{0,.735,0};link(ring(3),am,nitrogen,.245);
        for(int sign:{-1,1})link(am,am+V{sign*.35,.249,0},white,.125);
        double writing=step(.95,3.2,b.t),oxid=step(4.1,6.7,b.t);
        V group=ring(4)+V{.787,.435,.064};
        V ch=group+V{1.15,1.65,.16}*(1-writing);
        if(writing>.92)bond(ch,ring(4),.09,ink);
        sphere(ch,.279,mix(red,aqua,oxid),.4);
        for(int sign:{-1,1})link(ch,ch+V{.059,.254,sign*.42},white,.124);
        V ox=ch+V{.56,-.52,0.};
        link(ch,mix(ch+V{.36,-.29,0},ox+V{.36,-.29,0},oxid),white,.139);
        if(oxid>.02){bond(ch,ox,.09*oxid,aqua);sphere(ox,.24*oxid,oxygen,.12);}
        label(ch,1632,194,b.t<5.6?"CH₃":"CH₂OH",mix(red,aqua,oxid),step(2.4,3.35,b.t));
        label(ring(0),1026,903,"Cytosine",white);
        lens(cp,24);aperture=.51;
    }
    void probe(Beat b) {
        target={-2.8+4.6*b.u,.42,.0};sx=1350;sy=607;
        scale=126.-19.*b.u;pitch=.15;yaw=-.41+.46*b.u;roll=.25-.58*b.u;
        double phase=-.39+b.u*.97;
        looseDNA(72,phase);
        for(int i:{-22,-9,-7,5,11,18,26}){
            V n=radial(i,true,phase);
            methyl(centerline(i,true)+n*.59,n,.97);
        }
        V n=radial(5,true,phase);
        V p=centerline(5,true)+n*1.04;
        V pos=p+n*(1.04+4.4*(1-step(.15,4.25,b.t)));
        protein(pos,{1.15,.82,1.03},mint,48,.2*b.u);
        ribbon(pos,pos+V{1.2,.69,.13},.34,mint,37);
        protein(pos+V{1.62,1.,.05},{.82,.93,1.03},rgb(0x87B8E7),72,-.23);
        label(pos,1578,202,"MeCP2–GST probe",mint,step(3.2,4.6,b.t));
        label(centerline(-7,true)+radial(-7,true,phase)*1.04,1060,832,"Modified DNA",red);
        lens(p,38);aperture=.64;
    }
    void reader(Beat b) {
        bool complex=b.id==11;
        target={6.7,.05,3.25};scale=complex?74:80;sx=1314;sy=523;
        pitch=.20-.12*b.u;yaw=(complex?.16:-.16)+(complex?-.33:.32)*b.u;
        chromatin();tailUb(dockUb);sequenceMarks();
        double bind=complex?1:step(1.4,5.4,b.t);
        double recruitment=complex?step(.48,4.8,b.t):0;
        double release=complex?step(6.65,8.7,b.t):0;
        V ligand=V{8.5,-1.63,4.85};
        V factor=ligand+V{.24,1.21,.14}+V{1.45,5.8,1.9}*(1-bind);
        bond({8.48,-2.32,4.56},ligand,.10,red);sphere(ligand,.29,red,.62);
        auto readerCol=rgb(0x5FDE9B);
        protein(factor,{1.17,1.09,1.1},readerCol,84,.4-.29*bind);
        V nid=factor+V{1.70,1.40,-.46};
        ribbon(factor,nid,.71,readerCol,2,.147);
        protein(nid,{.73,.55,.52},readerCol,480,.24);
        ribbon(nid,nid+V{1.82,.46,-.45},.45,readerCol*.83,21,.141);
        V k27={4.98,.27,5.32};
        ribbon({1.41,1.56,1.91},k27,1.09,ink,7,.16);
        V ac=k27+V{.38,.22,.08};
        if(release<.996) {
            sphere(ac,.28*(1-release),aqua,.49);
            sphere(ac+V{.20,.19,0}*(1-release),.156*(1-release),white,.15);
        }
        if(complex){
            V shift=V{.42,5.9,-.42}*(1-recruitment);
            V ncor=nid+V{-.78,1.32,-.51}+shift;
            V hdac=V{6.40,1.26,5.29}+shift+V{.22,1.26,-.28}*release;
            ribbon(ncor,hdac,1.24,rgb(0xE6A4E0),82,.18);
            protein(ncor,{1.89,1.11,1.12},pink,57,.56);
            protein(ncor+V{-1.85,.43,.18},{1.01,.81,.95},pink*.89,19,.2);
            protein(hdac,{1.09,1.36,1.09},rgb(0xC599FC),97,.74+.29*release);
            label(ncor,1635,165,"NCoR/SMRT",pink,step(3.1,4.5,b.t));
            label(hdac,1035,190,"HDAC3",lilac,step(3.3,4.6,b.t));
            label(k27,948,730,b.t<7.7?"H3K27ac":"H3K27",aqua);
            label(factor,1650,790,"MeCP2",mint);
        } else {
            label(ligand,1497,884,"5mCG or mCAC",red);
            label(factor,1696,211,"MeCP2",mint,step(3.94,5.5,b.t));
        }
        lens(complex?ac:ligand,25);aperture=.49;
    }
    void transcription(Beat b){
        target={.5,.6,1.};scale=89;pitch=.17;yaw=.31-.52*b.u;roll=-.17+.19*b.u;
        sx=1385;sy=563;looseDNA(68,.41);
        V pol={-1.9+4.35*b.u,1.55,.17};
        for(int i=0;i<5;i++){
            V radius={1.29,1.26,1.41};double a=i*2*circlePi/5.;
            protein(pol+V{1.46*cos(a),1.05*sin(a),-.8+sin(a)},radius,mint*(.85+.12*sin(a)),180+i);
        }
        V p=pol+V{-.5,.55,.29};
        for(int i=1;i<56+int(b.u*80);i++){
            double f=i*.058;
            V next=pol+V{-.55-f*.88,.56+f*.75+.34*sin(2.4*f+.55*time),.3+.76*sin(f*2.9+.4*time)};
            bond(p,next,.08,pink);sphere(next,.133,pink,.17);p=next;
        }
        label(pol,1680,246,"RNA polymerase II",mint);
        label(pol+V{-3.4,3.14,.37},1018,181,"RNA",pink,step(.3,1.45,b.t));
        lens(pol,54);aperture=.49;
    }
    void make(Beat b) {
        switch(b.id){
            case 0:opening(b);break;
            case 1:case 2:turnover(b);break;
            case 3:case 4:case 5:enzyme(b);break;
            case 6:case 8:background(b);break;
            case 7:oxidation(b);break;
            case 9:probe(b);break;
            case 10:case 11:reader(b);break;
            case 12:transcription(b);break;
            case 13:reader(Beat(118.+b.u*2.9));labels.clear();chart=.81;dim=0;break;
        }
    }
};
