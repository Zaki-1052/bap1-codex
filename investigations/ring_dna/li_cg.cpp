// investigations/ring_dna/li_cg.cpp
// Read Li et al.'s GSE141587 allC files (1-indexed, chromosome labels without 'chr').
// Emit CG records on both strands as mm10 dyad coordinates. std::uint32_t protects high-depth sites.
#include <zlib.h>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>

using std::uint32_t;
using std::uint64_t;
using std::runtime_error;

static uint32_t integer(const char *s){
    if(!s || *s==0) throw runtime_error("missing integer");
    uint64_t v=0;
    while(*s){
        if(*s<'0'||*s>'9') throw runtime_error("bad integer");
        v=v*10+(*s-'0');
        if(v>UINT32_MAX) throw runtime_error("uint32 overflow");
        ++s;
    }
    return static_cast<uint32_t>(v);
}

int main(int argc,char** argv){
    if(argc!=3) return 1;
    auto src=gzopen(argv[1],"rb");
    if(!src||gzbuffer(src,1024*256)!=0) throw runtime_error("gzip open");
    std::ofstream out(argv[2],std::ios::binary);
    if(!out) throw runtime_error("output open");
    uint64_t lines=0,matched=0,methylated=0,covered=0,minus=0;
    char line[2048];
    while(gzgets(src,line,sizeof line)){
        ++lines;
        char *p[7]={line};
        int field=0;
        for(char *s=line;*s;s++){
            if(*s=='\t'){
                if(++field>=7) throw runtime_error("extra column");
                p[field]=s+1;
                *s=0;
            }else if(*s=='\n'||*s=='\r'){*s=0;break;}
        }
        if(field!=6) throw runtime_error("expected 7 columns on line "+std::to_string(lines));
        if(lines%100000000==0) std::cerr<<"lines "<<lines<<" cg "<<matched<<'\n';
        if(p[3][0]!='C'||p[3][1]!='G') continue;
        if(std::strncmp(line,"chr",3)==0) throw runtime_error("unexpected chromosome labels");
        if(!*line||std::strspn(line,"0123456789")!=std::strlen(line)) continue;
        auto chrom=integer(line);
        if(chrom<1||chrom>19) continue;
        if((p[2][0]!='+'&&p[2][0]!='-')||p[2][1]) throw runtime_error("strand");
        bool rev=p[2][0]=='-';
        auto pos=integer(p[1]),m=integer(p[4]),n=integer(p[5]);
        if(!n||m>n||pos<1+uint32_t(rev)) throw runtime_error("invalid site or depth");
        uint32_t a[4]={chrom+(rev?32u:0u),pos-1-uint32_t(rev),m,n};
        out.write(reinterpret_cast<const char*>(a),sizeof a);
        matched++;
        methylated+=m;
        covered+=n;
        minus+=rev;
    }
    if(!gzeof(src)||gzclose(src)!=Z_OK) throw runtime_error("gzip integrity");
    out.close();
    if(!out||matched<1||minus==0||minus>=matched) throw runtime_error("invalid output");
    std::cout<<lines<<'\t'<<matched<<'\t'<<methylated<<'\t'<<covered<<'\t'<<minus<<'\n';
}
