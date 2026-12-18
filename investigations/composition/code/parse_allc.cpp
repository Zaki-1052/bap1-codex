// investigations/composition/code/parse_allc.cpp
// Process public gzip ALLC tables. Keep only autosomal CG and CAC as 0-based positions.
// Each record has 4-byte base position, 1-byte chromosome, 1-byte context, and two 2-byte counts.
#include <zlib.h>
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <fstream>
#include <stdexcept>
#include <string>
#include <array>
#include <cassert>
using namespace std;

static uint32_t number(const char* s) {
    if(!*s) throw runtime_error("empty field");
    uint32_t z=0;
    while(*s) {
        if(*s<'0' || *s>'9' || z>429496728) throw runtime_error("invalid number");
        z=z*10+*s-'0'; ++s;
    }
    return z;
}

int main(int argc,char** argv) {
    if(argc!=3) return 1;
    gzFile f=gzopen(argv[1],"rb");
    if(!f) throw runtime_error("gzopen failed");
    gzbuffer(f,262144);
    ofstream target(argv[2],ios::binary);
    if(!target) throw runtime_error("write failed");
    uint64_t n=0,aut=0,cg=0,cac=0,cgm=0,cgu=0,cm=0,cu=0;
    char line[1024];
    while(gzgets(f,line,sizeof(line))) {
        ++n;
        char* a[7]; int fields=0;
        a[0]=line;
        for(char* s=line;*s;++s) {
            if(*s=='\t') {
                *s=0;
                if(++fields>6) throw runtime_error("extra field");
                a[fields]=s+1;
            }
            else if(*s=='\n' || *s=='\r') { *s=0; break; }
        }
        if(fields!=6)throw runtime_error("expected 7 fields");
        if(strncmp(a[0],"chr",3)!=0) throw runtime_error("expected UCSC names");
        if(!a[0][3] || strspn(a[0]+3,"0123456789")!=strlen(a[0]+3))continue;
        auto ch=number(a[0]+3);
        if(ch<1 || ch>19) continue;
        ++aut;
        bool iscg=strncmp(a[3],"CG",2)==0;
        bool iscac=strcmp(a[3],"CAC")==0;
        if(!iscg && !iscac) continue;
        uint8_t chr=ch,ctx=iscg?0:1;
        if(strcmp(a[2],"-")==0)ctx+=2;
        else if(strcmp(a[2],"+")!=0)throw runtime_error("strand");
        const auto p=number(a[1]),m=number(a[4]),t=number(a[5]);
        if(m>t || t>65535 || t==0 || p<1) throw runtime_error("bad count");
        uint32_t pos=p-1;
        uint16_t met=m,cov=t;
        if(iscg){++cg;cgm+=m;cgu+=t;}
        else{++cac;cm+=m;cu+=t;}
        target.write(reinterpret_cast<const char*>(&pos),4);
        target.write(reinterpret_cast<const char*>(&chr),1);
        target.write(reinterpret_cast<const char*>(&ctx),1);
        target.write(reinterpret_cast<const char*>(&met),2);
        target.write(reinterpret_cast<const char*>(&cov),2);
    }
    if(!gzeof(f) || gzclose(f)!=Z_OK || !target.good())throw runtime_error("I/O or checksum failure");
    target.close();
    if(!target.good())throw runtime_error("output incomplete");
    if(!cg || !cac)throw runtime_error("no CG or CAC records");
    cout<<n<<"\t"<<aut<<"\t"<<cg<<"\t"<<cgm<<"\t"<<cgu<<"\t"<<cac<<"\t"<<cm<<"\t"<<cu<<endl;
}
