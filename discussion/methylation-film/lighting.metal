// discussion/methylation-film/lighting.metal
#include <metal_stdlib>
using namespace metal;
struct Ball { float4 xyzr; float4 color; };
struct Camera { float w,h,time,fade,focus,aperture,dim,chart; };
struct Vertex { float4 position [[position]]; float2 p; float4 rgb; float depth; float r; };
struct Surface { float4 base [[color(0)]]; float4 normal [[color(1)]]; float z [[depth(any)]]; };
vertex Vertex place(uint id [[vertex_id]],uint j [[instance_id]],
                    constant Camera &c [[buffer(0)]], device const Ball* balls [[buffer(1)]]) {
    Ball b=balls[j];
    float2 corner=float2(float(id&1),float(id>>1))*2.-1.;
    float2 pos=(b.xyzr.xy+b.xyzr.w*corner)/float2(960.,540.)-1.;
    Vertex v; v.position=float4(pos.x,-pos.y,.5,1.);
    v.p=corner; v.rgb=b.color;v.depth=b.xyzr.z;v.r=b.xyzr.w; return v;
}
fragment Surface surf(Vertex v [[stage_in]]) {
    float rr=dot(v.p,v.p);
    if(rr>1.)discard_fragment();
    float z=sqrt(max(0.,1.-rr));
    Surface s;
    s.z=clamp(.5-(v.depth+v.r*z)/8192.,.0001,.9999);
    s.base=v.rgb; s.normal=float4(v.p,z,v.depth+v.r*z); return s;
}
float hash21(float2 p) {
    float3 p3=fract(float3(p.xyx)*float3(.1031,.1030,.0973));
    p3+=dot(p3,p3.yzx+33.33);
    return fract((p3.x+p3.y)*p3.z);
}
float3 water(float2 uv,float t){
    float2 f=(uv-float2(.68+.045*sin(.15*t),.44))*float2(1.65,1);
    float3 a=float3(.012,.027,.068)+float3(.025,.125,.165)*exp(-dot(f,f)*4.);
    a+=float3(.06,.033,.108)*exp(-8.*dot(f+float2(.46,-.25),f+float2(.46,-.25)));
    // Four depth planes of defocused scatter, advected with the camera.
    for(int i=0;i<4;i++) {
        float k=float(i);
        float2 cell=uv*float2(1.77778,1.)*(6.+k*8.)+t*float2(.041+.01*k,-.016+.004*k)+k*23.;
        float2 h=floor(cell); float seed=hash21(h);
        float2 d=fract(cell)-.5-.6*(float2(hash21(h+5.27),hash21(h-3.1))-.5);
        float r=length(d)*(11.+k*9.)/(.14+seed);
        a+=mix(float3(.2,.6,.78),float3(.95,.64,.29),step(.92,hash21(h+.42)))*(.45+.55*sin(t*.54+seed*45.))*exp(-r*r)*(.12+.035*k);
    }
    return a;
}
kernel void light(texture2d<float,access::read> base [[texture(0)]],
                  texture2d<float,access::read> shape [[texture(1)]],
                  texture2d<float,access::write> out [[texture(2)]],
                  constant Camera &c [[buffer(0)]], uint2 p [[thread_position_in_grid]]) {
    if(p.x>=uint(c.w)||p.y>=uint(c.h)) return;
    float2 uv=(float2(p)+.5)/float2(c.w,c.h);
    float4 normal=shape.read(p);
    float3 bg=water(uv,c.time);
    if(normal.z<=0.){out.write(float4(bg,0),p);return;}
    float4 m=base.read(p);
    float z=normal.w; float3 n=normal.xyz;
    float noise=hash21(float2(p));
    float ao=0.,shadow=0.;
    float2 scale=float2(c.w/1920.);
    const float ga=2.39996323;
    float a=noise*6.283185;
    float2 d=float2(cos(a),sin(a));
    for(int j=0;j<24;j++) {
        float r=2.+(float(j)+.5)*(float(j)+.5)*.117;
        float2 dp=d*r;
        uint2 q=uint2(clamp(float2(p)+dp*scale,0.,float2(c.w-1,c.h-1)));
        float4 s=shape.read(q);
        float dz=s.w-z;
        float3 v=float3(dp,dz);
        float k=step(.001,s.z)*max(0.,dot(n,normalize(v))-.07)*saturate(1.-length(v)*.0085);
        ao+=k;
        shadow+=k*max(0.,dot(d,float2(-.58,-.81)));
        d=float2(d.x*cos(ga)-d.y*sin(ga),d.x*sin(ga)+d.y*cos(ga));
    }
    float3 key=normalize(float3(-.65,-.94,.82)), rim=normalize(float3(.75,-.4,-.45));
    float D=saturate((dot(n,key)+.25)/1.25);
    float edge=pow(saturate(1.-n.z),2.7);
    float spec=pow(saturate(dot(normalize(key+float3(0.,0.,1.)),n)),26.);
    float3 albedo=m.rgb;
    float3 rgb=albedo*(float3(.24,.29,.40)+D*float3(.86,.83,.75));
    rgb+=spec*(.28+.10*m.a)*float3(1.,.96,.91);
    rgb+=float3(.32,.75,.96)*(.76*pow(saturate(dot(n,rim)),3.)+.31*edge);
    rgb*=exp(-.165*ao-.155*shadow);
    rgb+=m.a*albedo*.75;
    float fog=saturate((c.focus-z-120.)*.00087);
    rgb=mix(rgb,bg,fog*.9);
    out.write(float4(rgb,saturate(abs(z-c.focus)*c.aperture*.004)),p);
}
kernel void finish(texture2d<float,access::sample> source [[texture(0)]],
                   device uchar4* dest [[buffer(0)]],constant Camera &c [[buffer(1)]],
                   uint2 p [[thread_position_in_grid]]) {
    if(p.x>=uint(c.w)||p.y>=uint(c.h))return;
    const sampler samp(coord::pixel,address::clamp_to_edge,filter::linear);
    float2 xy=float2(p)+.5;
    float2 uv=xy/float2(c.w,c.h);
    float4 s=source.sample(samp,xy);
    float3 col=s.rgb;
    float2 off=float2(.67,.744);
    float blur=.43+s.a*s.a*7.4*c.w/1920.;
    for(int i=1;i<=12;i++){
        float r=blur*sqrt(float(i)/12.);
        col+=source.sample(samp,xy+r*off).rgb;
        off=float2(-.737369*off.x-.67549*off.y,.67549*off.x-.737369*off.y);
    }
    col/=13.;
    float2 q=uv*2.-1.;
    col*=1.-.19*dot(q,q);
    col=mix(col,float3(.014,.033,.069),c.dim*(1.-smoothstep(.30,.505,uv.x))*.944);
    col=mix(col,float3(.014,.035,.069),c.chart);
    col+=.011*(hash21(xy+c.time)-.5);
    col*=c.fade;
    dest[p.y*uint(c.w)+p.x]=uchar4(255.*saturate(float4(col.bgr,1.)));
}
