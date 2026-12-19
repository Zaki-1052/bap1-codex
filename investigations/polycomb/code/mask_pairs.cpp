// investigations/polycomb/code/mask_pairs.cpp
// Preserve SRA spot IDs and mate endpoints, including failure categories, to compare two references.
#include <htslib/sam.h>
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

struct Pair {
    uint32_t spot;
    uint32_t first_start, second_start; // zero-based alignment starts if proper
    uint16_t first_bp, second_bp;       // width on reference, including deleted bases
    uint8_t chromosome;                 // 1-19, X=20, Y=21, M=22, other=23
    uint8_t quality, first_forward;
    uint8_t state;                      // 0 unmapped, 1 one mapped, 2 two unpaired, 3 proper
};
static_assert(sizeof(Pair)==20, "Unexpected record alignment");

void require(bool ok, const char *reason) {
    if (!ok) throw std::runtime_error(reason);
}

int main(int count, char** args) {
    require(count==3, "Provide input SAM and output binary file");
    samFile *input = sam_open(args[1],"r");
    require(input!=nullptr,"Cannot open SAM");
    sam_hdr_t *header = sam_hdr_read(input);
    require(header!=nullptr && sam_hdr_nref(header)==66, "Expected 66 mouse reference sequences");
    std::vector<uint8_t> ids(sam_hdr_nref(header),23);
    for(int i=1;i<=22;++i) {
        std::string name = i==20?"chrX":i==21?"chrY":i==22?"chrM":"chr"+std::to_string(i);
        int k=sam_hdr_name2tid(header,name.c_str());
        require(k>=0,"Primary contig missing");
        ids[k]=uint8_t(i);
    }
    FILE *output=fopen(args[2],"wb");
    require(output!=nullptr,"Cannot open output file");
    bam1_t *r1=bam_init1(),*r2=bam_init1();
    int status;
    size_t states[4]{},autosomes=0,high=0,disagree=0;
    while((status=sam_read1(input,header,r1))>=0) {
        require(sam_read1(input,header,r2)>=0,"Missing second record");
        if(r1->core.flag & BAM_FREAD2) std::swap(r1,r2);
        const auto &a = r1->core;
        const auto &b = r2->core;
        require((a.flag & BAM_FREAD1) && (b.flag & BAM_FREAD2), "Mate flags");
        require(((a.flag|b.flag) & (BAM_FSECONDARY|BAM_FSUPPLEMENTARY))==0,"Unexpected multiple records");
        require(std::strcmp(bam_get_qname(r1),bam_get_qname(r2))==0,"Mate name mismatch");
        char *end=nullptr;
        auto id=std::strtoul(bam_get_qname(r1),&end,10);
        require(end!=nullptr && *end=='\0' && id>0 && id<=UINT32_MAX,"Non-numeric spot ID");
        Pair record{};
        record.spot=uint32_t(id);
        record.state=uint8_t(!(a.flag & BAM_FUNMAP))+uint8_t(!(b.flag & BAM_FUNMAP));
        require((a.flag & BAM_FPROPER_PAIR)==(b.flag & BAM_FPROPER_PAIR),"Asymmetric pair flags");
        if(a.flag & BAM_FPROPER_PAIR) {
            require(record.state==2 && a.tid>=0 && a.tid==b.tid,"Mates inconsistent");
            require(a.mtid==b.tid && b.mtid==a.tid && a.mpos==b.pos && b.mpos==a.pos,"Mate positions");
            auto width_a = bam_endpos(r1)-a.pos;
            auto width_b = bam_endpos(r2)-b.pos;
            auto left = std::min(a.pos,b.pos);
            auto right = std::max(bam_endpos(r1),bam_endpos(r2));
            require(left>=0 && right<=sam_hdr_tid2len(header,a.tid) && right<=UINT32_MAX,"Out of range");
            require(width_a>0 && width_b>0 && right-left<=UINT16_MAX,"Invalid length");
            record.state=3;
            record.first_start=uint32_t(a.pos);
            record.second_start=uint32_t(b.pos);
            record.first_bp=uint16_t(width_a);
            record.second_bp=uint16_t(width_b);
            record.chromosome=ids[a.tid];
            record.quality=std::min(a.qual,b.qual);
            record.first_forward=uint8_t(!(a.flag & BAM_FREVERSE));
            if(record.chromosome<=19) {
                ++autosomes;
                high+=record.quality>=30;
                disagree+=std::abs(a.isize)!=right-left || std::abs(b.isize)!=right-left;
            }
        }
        ++states[record.state];
        require(fwrite(&record,sizeof(record),1,output)==1,"Write error");
    }
    require(status==-1 && fclose(output)==0,"Corrupt SAM or output error");
    bam_destroy1(r1); bam_destroy1(r2);
    sam_hdr_destroy(header);
    require(sam_close(input)==0, "Close error");
    for(size_t s:states) std::cout << s << '\t';
    std::cout << autosomes << '\t' << high << '\t' << disagree << '\n';
}
