// investigations/fragments/pairs.cpp
// Read consecutive mates from Bowtie 2 in its default single-alignment mode.
// Save outer endpoints and minimum MAPQ for proper autosomal fragments, count sex chromosomes.
#include <htslib/sam.h>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <iostream>
#include <algorithm>
#include <stdexcept>
#include <vector>
#include <string>
struct Frag {
    uint32_t left;
    uint16_t span;
    uint8_t chr, quality, fwd_r1;
    uint8_t pad[3];
};
static_assert(sizeof(Frag)==12,"Record layout");
int main(int argc,char** argv) {
    if (argc!=3) throw std::runtime_error("Input SAM or BAM and output path required");
    samFile* in=sam_open(argv[1],"r");
    if (!in) throw std::runtime_error("Input error");
    auto *hdr=sam_hdr_read(in);
    if (!hdr) throw std::runtime_error("SAM header missing");
    std::vector<unsigned> code(sam_hdr_nref(hdr),0);
    for(unsigned j=1;j<=21;++j){
        std::string tag=j==20?"chrX":j==21?"chrY":"chr"+std::to_string(j);
        int tid=sam_hdr_name2tid(hdr,tag.c_str());
        if(tid<0) throw std::runtime_error("Chromosome absent");
        code[tid]=j;
    }
    FILE *out=fopen(argv[2],"wb");
    if (!out) throw std::runtime_error("Output open error");
    auto *r1=bam_init1(), *r2=bam_init1();
    uint64_t n=0,proper=0,aut=0,q30=0,sx=0,sy=0,disagree=0;
    int status;
    while ((status=sam_read1(in,hdr,r1))>=0) {
        if(sam_read1(in,hdr,r2)<0)throw std::runtime_error("Missing mate");
        if (r1->core.flag&BAM_FREAD2)std::swap(r1,r2);
        auto& a=r1->core;auto& b=r2->core;
        if(!(a.flag&BAM_FREAD1)||!(b.flag&BAM_FREAD2)||
           ((a.flag|b.flag)&(BAM_FSECONDARY|BAM_FSUPPLEMENTARY))||
           strcmp(bam_get_qname(r1),bam_get_qname(r2))!=0)
            throw std::runtime_error("Records not paired by read name");
        ++n;
        if (!(a.flag&BAM_FPROPER_PAIR) || !(b.flag&BAM_FPROPER_PAIR))continue;
        if (a.tid<0||a.tid!=b.tid||a.mtid!=b.tid||a.mpos!=b.pos||b.mpos!=a.pos)
            throw std::runtime_error("Mate mapping mismatch");
        ++proper;
        unsigned chrom=code[a.tid];
        if (chrom==20)++sx;
        if (chrom==21)++sy;
        if (chrom==0||chrom>19)continue;
        auto left=std::min(a.pos,b.pos);
        auto right=std::max(bam_endpos(r1),bam_endpos(r2));
        auto span=right-left;
        if (left<0||right>sam_hdr_tid2len(hdr,a.tid)||span<1||span>65535)
            throw std::runtime_error("Unexpected interval");
        if (std::abs(a.isize)!=span||std::abs(b.isize)!=span)++disagree;
        Frag record{uint32_t(left),uint16_t(span),uint8_t(chrom),std::min(a.qual,b.qual),
                    uint8_t(!(a.flag&BAM_FREVERSE)),{0,0,0}};
        if(fwrite(&record,sizeof(record),1,out)!=1)throw std::runtime_error("Output error");
        ++aut;
        if(record.quality>=30)++q30;
    }
    if(status!=-1||fclose(out))throw std::runtime_error("Truncated input or incomplete write");
    bam_destroy1(r1);bam_destroy1(r2);sam_hdr_destroy(hdr);
    if(sam_close(in)!=0)throw std::runtime_error("Input close error");
    std::cout<<n<<'\t'<<proper<<'\t'<<aut<<'\t'<<q30<<'\t'<<sx<<'\t'<<sy<<'\t'<<disagree<<'\n';
}
