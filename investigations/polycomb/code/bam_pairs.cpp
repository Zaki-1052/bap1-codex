// investigations/polycomb/code/bam_pairs.cpp
// Pair coordinate-sorted BAM records for proper autosomal fragments. Compare against independent pysam extraction.
#include <htslib/sam.h>
#include <cstdlib>
#include <cstdio>
#include <iostream>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>
#include <algorithm>
#include <stdexcept>

struct Fragment {
    uint32_t left;
    uint16_t span;
    uint8_t ch, mapq, fwd_r1, pad[3];
};
static_assert(sizeof(Fragment)==12,"Record size");
struct Mate {
    int64_t left,right,mpos,tlen;
    uint8_t quality,read1,fwd;
};

int main(int argc,char**argv) {
    if(argc!=3) throw std::runtime_error("supply sorted BAM and output binary");
    auto input=sam_open(argv[1],"rb");
    if(!input)throw std::runtime_error("read failed");
    auto h=sam_hdr_read(input);
    if(!h)throw std::runtime_error("header missing");
    std::vector<uint8_t> names(sam_hdr_nref(h),0);
    for(unsigned i=1;i<=21;++i){
        std::string chr=(i==20?"chrX":(i==21?"chrY":"chr"+std::to_string(i)));
        int tid=sam_hdr_name2tid(h,chr.c_str());
        if(tid<0)throw std::runtime_error("chromosome missing");
        names[tid]=i;
    }
    auto out=fopen(argv[2],"wb");
    if(!out)throw std::runtime_error("open output failed");
    std::unordered_map<std::string,Mate> waiting;
    int32_t last=-1;
    int64_t lastpos=-1;
    uint64_t rows=0, eligible=0, pairs=0, autos=0, x=0,y=0,q30=0,mismatch=0;
    auto rec=bam_init1();
    int status;
    while((status=sam_read1(input,h,rec))>=0){
        ++rows;
        auto& r=rec->core;
        if(!(r.flag&BAM_FPROPER_PAIR)||(r.flag&(BAM_FSECONDARY|BAM_FSUPPLEMENTARY|BAM_FUNMAP|BAM_FMUNMAP)))continue;
        if(r.tid<0||r.mtid!=r.tid)throw std::runtime_error("proper pair on different chromosomes");
        auto num=names[r.tid];
        if(!num)continue;
        if(r.tid!=last){
            if(!waiting.empty()||r.tid<last)throw std::runtime_error("unsorted or missing mate at chromosome boundary");
            last=r.tid;
            lastpos=-1;
        }
        if(r.pos<lastpos)throw std::runtime_error("not sorted");
        lastpos=r.pos;
        if(((r.flag&BAM_FREAD1)!=0)==((r.flag&BAM_FREAD2)!=0))throw std::runtime_error("read ID invalid");
        ++eligible;
        std::string id=bam_get_qname(rec);
        Mate m={r.pos,bam_endpos(rec),r.mpos,r.isize,r.qual,uint8_t((r.flag&BAM_FREAD1)!=0),uint8_t(!(r.flag&BAM_FREVERSE))};
        auto it=waiting.find(id);
        if(it==waiting.end()){
            if(r.mpos<r.pos)throw std::runtime_error("unpaired mate");
            waiting.emplace(id,m);
            if(waiting.size()>1000000)throw std::runtime_error("unexpected mate buffer");
            continue;
        }
        const auto prev=it->second;
        waiting.erase(it);
        if(prev.left!=m.mpos||prev.mpos!=m.left||prev.read1==m.read1)throw std::runtime_error("invalid matching mate");
        ++pairs;
        if(num==20){++x;continue;}
        if(num==21){++y;continue;}
        auto left=std::min(prev.left,m.left);
        auto end=std::max(prev.right,m.right);
        auto span=end-left;
        if(left<0||span<1||span>65535||end>sam_hdr_tid2len(h,r.tid))throw std::runtime_error("invalid fragment bounds");
        if(std::abs(prev.tlen)!=span||std::abs(m.tlen)!=span)++mismatch;
        Fragment f={uint32_t(left),uint16_t(span),num,std::min(prev.quality,m.quality),prev.read1?prev.fwd:m.fwd,{0,0,0}};
        if(fwrite(&f,sizeof(f),1,out)!=1)throw std::runtime_error("write failed");
        ++autos;
        if(f.mapq>=30)++q30;
    }
    if(status!=-1||fclose(out))throw std::runtime_error("incomplete file");
    if(!waiting.empty()||2*pairs!=eligible||pairs!=autos+x+y)throw std::runtime_error("incomplete paired output");
    bam_destroy1(rec);
    sam_hdr_destroy(h);
    if(sam_close(input))throw std::runtime_error("input close error");
    std::cout<<rows<<'\t'<<pairs<<'\t'<<autos<<'\t'<<q30<<'\t'<<x<<'\t'<<y<<'\t'<<mismatch<<'\n';
}
