// investigations/nanopore/decode.cpp
// Validate every pair of h and m rows before emitting compact per-strand counts.
// Caller reads a stream of blocks, each introduced by a text line with chromosome and record count.
// Each record in a block is 9 little-endian 32-bit unsigned integers. No output persists on disk.
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#include <zlib.h>

using Values=std::array<uint32_t,9>;
using Counts=std::array<uint32_t,7>;
uint64_t lineno=0;

void require(bool ok, const char *msg) {
    if (!ok) throw std::runtime_error("bedMethyl line "+std::to_string(lineno)+": "+msg);
}

uint32_t number(const char *s) {
    uint64_t v=0;
    require(*s!='\0',"empty count");
    for (;*s;s++) {
        require(*s>='0' && *s<='9',"invalid count");
        v=v*10+(*s-'0');
        require(v<2147483648UL,"unexpected number >2^31−1");
    }
    return static_cast<uint32_t>(v);
}

struct Row {
    std::string chrom;
    uint32_t pos,strand;
    bool h;
    Counts count; // H, M, U, deletion, low confidence, different base, no call
};

Row parse(char *s) {
    ++lineno;
    char *col[18]={s};
    unsigned n=1;
    for (char *x=s;*x;x++) {
        if (*x=='\t') {
            require(n<18,"unexpected extra field");
            *x='\0';
            col[n++]=x+1;
        } else if (*x=='\n') {*x='\0';break;}
    }
    require(n==18,"expected 18 tab-separated fields");
    uint32_t pos=number(col[1]);
    require(number(col[2])==pos+1 && number(col[6])==pos && number(col[7])==pos+1,"interval");
    require(!strcmp(col[8],"255,0,0"),"RGB");
    require(!strcmp(col[3],"h") || !strcmp(col[3],"m"),"modification type");
    bool h=col[3][0]=='h';
    require(!strcmp(col[5],"+") || !strcmp(col[5],"-"),"strand");
    uint32_t strand=col[5][0]=='-';
    uint32_t depth=number(col[9]), mod=number(col[11]), canon=number(col[12]), other=number(col[13]);
    require(depth>0 && depth==number(col[4]) && depth==uint64_t(mod)+canon+other,"valid coverage");
    char *end=nullptr;
    double percent=strtod(col[10],&end);
    require(end && end!=col[10] && *end=='\0' && std::isfinite(percent),"invalid percentage");
    require(std::abs(percent-100.0*mod/depth)<0.0051,"percent disagrees with counts");
    return Row{col[0],pos,strand,h,{{h ? mod : other,h ? other : mod,canon,number(col[14]),
                    number(col[15]),number(col[16]),number(col[17])}}};
}

void flush(const std::string& name, const std::vector<Values>& data) {
    if (data.empty()) return;
    std::printf("%s\t%zu\n",name.c_str(),data.size());
    require(fwrite(data.data(),sizeof(Values),data.size(),stdout)==data.size(),"write counts failed");
}

void decode(const char *path) {
    static_assert(sizeof(Values)==9*sizeof(uint32_t),"unexpected record size");
    uint32_t endian=1;
    require(*reinterpret_cast<unsigned char*>(&endian)==1,"little-endian host required");
    gzFile input=gzopen(path,"rb");
    require(input!=nullptr,"cannot open gzip stream");
    require(gzbuffer(input,1<<20)==0,"cannot set zlib buffer");
    char buf[2048];
    std::vector<Values> items;
    std::string chrom;
    while (gzgets(input,buf,sizeof(buf))) {
        Row a=parse(buf);
        require(gzgets(input,buf,sizeof(buf))!=nullptr,"missing paired row");
        Row b=parse(buf);
        require(a.chrom==b.chrom && a.pos==b.pos && a.strand==b.strand && a.h!=b.h,"unpaired H and M");
        require(a.count==b.count,"H and M rows disagree");
        if (a.chrom!=chrom) {
            flush(chrom,items);
            chrom=a.chrom;
            items.clear();
        }
        require(items.empty() || items.back()[0]<a.pos,"repeated or unordered reference position");
        const auto& c=a.count;
        items.push_back({{a.pos,a.strand,c[0],c[1],c[2],c[3],c[4],c[5],c[6]}});
    }
    require(gzeof(input),"incomplete gzip stream");
    require(gzclose(input)==Z_OK,"failed gzip check");
    flush(chrom,items);
    require(fflush(stdout)==0,"failed final write");
    std::cerr<<"zlib "<<zlibVersion()<<", validated "<<lineno<<" bedMethyl rows\n";
}

int main(int argc,char **argv) {
    try {
        if (argc!=2) throw std::invalid_argument("Usage: decode file.bed.gz");
        decode(argv[1]);
        return 0;
    }
    catch (const std::exception& e) {
        std::cerr<<e.what()<<"\n";
        return 1;
    }
}
