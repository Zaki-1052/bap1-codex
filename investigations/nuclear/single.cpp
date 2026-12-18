// investigations/nuclear/single.cpp
// Read unpaired ChIP-seq SAM from Bowtie 2. The sequenced end gives orientation, not fragment length.
#include <htslib/sam.h>
#include <iostream>
#include <algorithm>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>
struct Read { uint32_t start; uint16_t span; uint8_t chrom; uint8_t mapq; uint8_t reverse; uint8_t pad[3]; };
static_assert(sizeof(Read)==12);
int main() {
    samFile *f=sam_open("-","r");
    if(!f) throw std::runtime_error("SAM input failure");
    auto *h=sam_hdr_read(f);
    if(!h) throw std::runtime_error("header required");
    std::vector<uint8_t> code(sam_hdr_nref(h),0);
    for(int i=1;i<=19;++i){
        auto name=std::string("chr")+std::to_string(i);
        int c=sam_hdr_name2tid(h,name.c_str());
        if(c<0) throw std::runtime_error("missing autosome");
        code[c]=i;
    }
    auto *s=bam_init1();
    uint64_t n=0,bases=0,mapped=0,keep=0,q30=0;
    int status;
    while((status=sam_read1(f,h,s))>=0) {
        auto &v=s->core;
        if(v.flag&(BAM_FSECONDARY|BAM_FSUPPLEMENTARY|BAM_FPAIRED))throw std::runtime_error("not single-end primary");
        ++n;
        bases+=v.l_qseq;
        if(v.flag&BAM_FUNMAP)continue;
        ++mapped;
        if(v.tid<0||v.pos<0||bam_endpos(s)>sam_hdr_tid2len(h,v.tid))throw std::runtime_error("bounds");
        if(!code[v.tid])continue;
        auto w=bam_endpos(s)-v.pos;
        if(w<1||w>65535)throw std::runtime_error("alignment length");
        Read item{uint32_t(v.pos),uint16_t(w),code[v.tid],v.qual,uint8_t(bam_is_rev(s)),{0,0,0}};
        if(fwrite(&item,sizeof(Read),1,stdout)!=1)throw std::runtime_error("output");
        ++keep; q30+=v.qual>=30;
    }
    if(status!=-1 || fflush(stdout)!=0) throw std::runtime_error("incomplete stream");
    bam_destroy1(s);sam_hdr_destroy(h);
    if(sam_close(f))throw std::runtime_error("close");
    std::cerr<<n<<'\t'<<bases<<'\t'<<mapped<<'\t'<<keep<<'\t'<<q30<<'\n';
    return 0;
}
