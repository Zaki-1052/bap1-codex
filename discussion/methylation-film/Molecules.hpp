// discussion/methylation-film/Molecules.hpp
#pragma once
#include <array>
#include <algorithm>
#include <cmath>
#include <vector>
#include <cstdint>
#include <string>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
using std::sin;
using std::cos;
constexpr double circlePi=3.141592653589793;
struct V {
    double x=0,y=0,z=0;
    V operator+(V a)const{return {x+a.x,y+a.y,z+a.z};}
    V operator-(V a)const{return {x-a.x,y-a.y,z-a.z};}
    V operator*(double s)const{return{x*s,y*s,z*s};}
    V operator*(V s)const{return{x*s.x,y*s.y,z*s.z};}
};
inline V cross(V a,V b){return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
inline double dot(V a,V b){return a.x*b.x+a.y*b.y+a.z*b.z;}
inline double length(V a){return sqrt(dot(a,a));}
inline V unit(V a){return a*(1./std::max(1e-8,length(a)));}
inline double clamp01(double x){return std::clamp(x,0.,1.);}
inline double step(double a,double b,double t){double x=clamp01((t-a)/(b-a));return x*x*(3-2*x);}
inline V mix(V a,V b,double t){return a+(b-a)*t;}
inline V rgb(unsigned c){return V{double(c>>16&255),double(c>>8&255),double(c&255)}*(1./255.);}
inline V rotY(V a,double r){return {a.x*cos(r)+a.z*sin(r),a.y,a.z*cos(r)-a.x*sin(r)};}
inline V rotX(V a,double r){return {a.x,a.y*cos(r)-a.z*sin(r),a.y*sin(r)+a.z*cos(r)};}
struct Noise {
    uint32_t state;
    double rnd(){state=state*1664525u+1013904223u;return (state>>8)/16777216.;}
    V dir(){double f=rnd()*2*circlePi,z=2*rnd()-1,r=sqrt(1-z*z);return {cos(f)*r,sin(f)*r,z};}
};
const V gold=rgb(0xFFC442), mint=rgb(0x62E5B9), lilac=rgb(0xB698FF),
    aqua=rgb(0x33E0D3), red=rgb(0xFF7546), pink=rgb(0xEF659E), white=rgb(0xECF7FF),
    cyan=rgb(0x81CFFF), ink=rgb(0xBDD5EC), violet=rgb(0x896DEC);
struct Ball{float x,y,z,r,red,green,blue,emit;};
struct Camera {float w,h,time,fade,focus,aperture,dim,chart;};
struct Scene {
    std::vector<Ball> balls;
    V target{6,0,2};
    double yaw=0,pitch=.20,roll=0,scale=60,sx=1310,sy=529;
    double time=0,focus=0,aperture=.58,dim=1,chart=0;
    V project(V p) const {
        V v=rotX(rotY(p-target,yaw),pitch)*scale;
        double perspective=std::clamp(2600./(2600.-v.z),.25,2.7);
        return {sx+perspective*(v.x*cos(roll)-v.y*sin(roll)),
                sy-perspective*(v.x*sin(roll)+v.y*cos(roll)),v.z};
    }
    void sphere(V p,double r,V color,double light=0) {
        V a=project(p);r*=scale*std::clamp(2600./(2600.-a.z),.25,2.7);
        if(r<.25||a.x<-r||a.x>1920+r||a.y<-r||a.y>1080+r||a.z>2300)return;
        balls.push_back({float(a.x),float(a.y),float(a.z),float(r),float(color.x),
            float(color.y),float(color.z),float(light)});
    }
    void bond(V a,V b,double r,V c,double glow=0) {
        int n=std::clamp(int(length(a-b)/(r*.68))+1,1,80);
        for(int i=0;i<=n;i++)sphere(mix(a,b,double(i)/n),r,c,glow);
    }
    // Surface beads form deterministic, interlocking domains. These are not atomic coordinates.
    void protein(V center,V radii,V color,int seed,double spin=0,double illum=0) {
        Noise rnd{uint32_t(seed)*107663u+933};
        double R=std::max({radii.x,radii.y,radii.z});
        if(R<.02)return;
        int n=int(145+R*135);
        auto add=[&](V p,double r,V c){sphere(center+rotY(p*radii,spin),r*R,c,illum);};
        add({},.57*std::min({radii.x,radii.y,radii.z})/R,color*.86);
        for(int i=0;i<28;i++){
            V a=rnd.dir();add(a*.45,.31+rnd.rnd()*.09,color*.86);
        }
        for(int i=0;i<n;i++){
            V a=rnd.dir();
            double h=.75+.09*sin(4*a.x+seed)*cos(4*a.z+seed)+.07*sin(6*a.y-3*a.z);
            V pos=a*(h+.09*rnd.rnd());
            double sz=.096+.115*rnd.rnd();
            V col=color*(.83+.29*rnd.rnd());
            add(pos,sz,col);
            if(i%2==0)add(pos+a*(sz*.88),sz*.47,col*1.02);
        }
    }
    void ribbon(V a,V b,double bend,V c,int seed,double r=.14) {
        V last=a;
        for(int i=1;i<=26;i++){
            double t=i/26.;
            V p=mix(a,b,t)+V{.26*cos(t*10+seed),bend+.16*sin(t*12),.3*sin(9*t+seed)}*sin(circlePi*t);
            bond(last,p,r*.62,c*.82);sphere(p,r*(.83+.18*cos(i*4.)),c);last=p;
        }
    }
    // s follows DNA in base pairs. Around the octamer the superhelix is left-handed.
    static V centerline(double s,bool freeDNA){
        if(freeDNA)return {s*.34,.29*sin(.054*s),.18*cos(.09*s)};
        double u=std::clamp(s,-146.,0.)*.34/4.14;
        V q{4.12*sin(u),-2.32-.39*u,4.12*cos(u)};
        double f=s-std::clamp(s,-146.,0.);
        if(f!=0)q=q+V{.338*cos(u),-.032,-.338*sin(u)}*f+
            V{0,.00059*f*f,.18*sin(.07*f)};
        return q;
    }
    static V radial(double s,bool freeDNA,double phase) {
        V tangent=unit(centerline(s+.01,freeDNA)-centerline(s-.01,freeDNA));
        V e1=unit(cross(V{0,1,0},tangent));
        V e2=unit(cross(tangent,e1));
        double angle=2*circlePi*s/10.5+phase;
        return e1*cos(angle)+e2*sin(angle);
    }
    void dna(int lo,int hi,bool freeDNA=false,double phase=0){
        V old[2]{};
        const V backbone[]={rgb(0x73C6F1),rgb(0x497ECA)};
        const V base[]={rgb(0xEAD6A0),rgb(0xB4DAC3),rgb(0x85ABC8),rgb(0xB1ADC7)};
        Noise rng{157};
        for(int i=lo;i<=hi;i++){
            V b[2];int seq=int(4*rng.rnd());
            for(int side=0;side<2;side++) {
                double angle=phase+(side?2.48:0.);
                V c=centerline(i,freeDNA),u=radial(i,freeDNA,angle);
                V sugar=c+u*.91;
                b[side]=c+u*.58;
                if(i!=lo){
                    V mid=centerline(i-.5,freeDNA)+radial(i-.5,freeDNA,angle)*1.01;
                    bond(old[side],mid,.082,backbone[side]);
                    bond(mid,sugar,.082,backbone[side]);
                    sphere(mid,.135,backbone[side]*1.17);
                    sphere(mid+radial(i-.5,freeDNA,angle)*.123,.073,white*.84);
                }
                old[side]=sugar;
                sphere(sugar,.159,backbone[side]);
                bond(sugar,b[side],.105,backbone[side]);
                V m=mix(b[side],c,.65);
                bond(b[side],m,.116,base[(seq+2*side)%4]);
                sphere(m,.125,base[(seq+2*side)%4]);
            }
            bond(mix(b[0],b[1],.35),mix(b[0],b[1],.65),.069,rgb(0xD8E8FF));
        }
    }
    void octamer(){
        const V colors[]={rgb(0x798BB0),rgb(0x5D72A7),rgb(0x89A4C3),rgb(0x6577AE)};
        for(int k=0;k<2;k++)for(int j=0;j<4;j++){
            double a=j*circlePi/2+k*.61;
            V p{1.54*cos(a),k?.88:-.88,1.54*sin(a)};
            protein(p,{1.68,1.27,1.66},colors[j],12+j+4*k);
        }
        for(int j=0;j<4;j++){
            double a=j*circlePi/2+2.45;
            V d{cos(a),.1,sin(a)};
            ribbon(d*2.,d*4.2+V{.2,3.6+.27*sin(time+j),.1},.86,colors[j],j,.128);
        }
    }
    void methyl(V site,V n,double size,bool hydroxyl=false) {
        V p=site+n*(.52*size);
        if(size<.01)return;
        bond(site,p,.08,hydroxyl?aqua:red);
        sphere(p,.265*size,hydroxyl?aqua:red,.48);
        if(hydroxyl){sphere(p+n*.26,.168*size,white); }
    }
};
