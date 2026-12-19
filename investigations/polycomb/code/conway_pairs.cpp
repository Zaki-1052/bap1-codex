// investigations/polycomb/code/conway_pairs.cpp
// Compact consecutive Bowtie 1 mate records. Keep original SRA spot IDs until
// mouse and fly assignments are reconciled. Suppressed multi-hits can appear
// with both mates flagged unmapped even when --no-unal was requested.
#include <htslib/sam.h>
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

struct Record {
    uint32_t spot;
    uint32_t left;
    uint16_t span;
    uint8_t chromosome;  // 0 suppressed, 1..19 autosomes, 20..22 X/Y/M, 23 other mouse, 24 fly
    uint8_t forward;
};
static_assert(sizeof(Record)==12, "Unexpected ABI");
void require(bool ok, const char *message) {
    if(!ok) throw std::runtime_error(message);
}
int main(int argc,char** argv) {
    require(argc==4, "Specify species (mouse or fly), SAM file or - and output");
    bool fly=std::string(argv[1])=="fly";
    require(fly || std::string(argv[1])=="mouse", "Unknown species");
    auto *in=sam_open(argv[2],"r");
    require(in!=nullptr,"Cannot open SAM connection");
    auto *header=sam_hdr_read(in);
    require(header!=nullptr,"Cannot read header");
    require(sam_hdr_nref(header)==(fly?1870:66),"Unexpected assembly");
    std::vector<uint8_t> codes(sam_hdr_nref(header),fly?24:23);
    if(!fly) {
        for(int i=1;i<=22;++i){
            std::string tag=i==20?"chrX":i==21?"chrY":i==22?"chrM":"chr"+std::to_string(i);
            auto id=sam_hdr_name2tid(header,tag.c_str());
            require(id>=0,"Missing primary chromosome in mouse index");
            codes[id]=uint8_t(i);
        }
    }
    FILE* dest=fopen(argv[3],"wb");
    require(dest!=nullptr,"Cannot create output");
    bam1_t *a=bam_init1(),*b=bam_init1();
    int status=0;
    uint64_t suppressed=0,mapped=0,disagree=0;
    while ((status=sam_read1(in,header,a))>=0) {
        require(sam_read1(in,header,b)>=0,"Unpaired SAM record");
        if(a->core.flag&BAM_FREAD2)std::swap(a,b);
        const auto &p=a->core;
        const auto &q=b->core;
        require((p.flag&BAM_FREAD1)&&(q.flag&BAM_FREAD2),"Unmatched first/second mates");
        require(((p.flag|q.flag)&(BAM_FSECONDARY|BAM_FSUPPLEMENTARY))==0,"Unexpected supplementary record");
        require(strcmp(bam_get_qname(a),bam_get_qname(b))==0,"Discordant names");
        char* end=nullptr;
        auto id=strtoul(bam_get_qname(a),&end,10);
        require(end!=nullptr&&*end=='\0'&&id>0&&id<=UINT32_MAX,"Non-numeric spot name");
        Record rec {uint32_t(id),0,0,0,0};
        if((p.flag&BAM_FUNMAP)&&(q.flag&BAM_FUNMAP)) {
            ++suppressed;
        } else {
            require((p.flag&BAM_FPROPER_PAIR)&&(q.flag&BAM_FPROPER_PAIR),"Nonconcordant or mixed alignment");
            require(p.tid>=0&&p.tid==q.tid&&p.mtid==q.tid&&q.mtid==p.tid&&p.mpos==q.pos&&q.mpos==p.pos,"Mate position mismatch");
            auto left=std::min(p.pos,q.pos);
            auto right=std::max(bam_endpos(a),bam_endpos(b));
            auto span=right-left;
            require(left>=0&&right<=sam_hdr_tid2len(header,p.tid)&&span>=1&&span<=UINT16_MAX,"Invalid fragment bounds");
            rec.left=uint32_t(left);
            rec.span=uint16_t(span);
            rec.chromosome=codes[p.tid];
            rec.forward=uint8_t(!(p.flag&BAM_FREVERSE));
            ++mapped;
            if(std::abs(p.isize)!=span||std::abs(q.isize)!=span)++disagree;
        }
        require(fwrite(&rec,sizeof(rec),1,dest)==1,"Write failure");
    }
    require(status==-1&&fclose(dest)==0,"Incomplete file");
    bam_destroy1(a);bam_destroy1(b);
    sam_hdr_destroy(header);
    require(sam_close(in)==0,"SAM close error");
    std::cout<<mapped<<'\t'<<suppressed<<'\t'<<disagree<<'\n';
}
