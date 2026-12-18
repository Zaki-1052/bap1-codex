// investigations/long_genes/intron_pairs.cpp
// For a strand-specific RNA pair, classify reference-aligned bases only.
// Both mates must be unique, unspliced and inside the same gene and decile.
#include <htslib/sam.h>
#include <algorithm>
#include <array>
#include <cstdint>
#include <stdexcept>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

using std::string;
using std::vector;
using std::runtime_error;

struct Interval {
    int64_t start, end;
    int id;
};
struct Counts {
    string label;
    bool plus;
    std::array<int64_t,6> outcome{};
};
struct End {
    int id;
    int64_t position,other,stop;
    int orientation,quality;
    bool first,clipped,insertion;
};

int at(const vector<Interval>& bed, int64_t pos, int64_t end) {
    auto it=std::upper_bound(bed.begin(),bed.end(),pos,
                            [](int64_t q,const Interval& t){return q<t.start;});
    if (it==bed.begin()) return -1;
    --it;
    return it->end>=end ? it->id : -1;
}

void load(const char* filename, sam_hdr_t* h, vector<vector<Interval>>& bed, vector<Counts>& counts) {
    std::ifstream input(filename);
    string line;
    if(!std::getline(input,line)||line!="GeneID\tChr\tStart\tEnd\tStrand")
        throw runtime_error("Check SAF header");
    std::unordered_map<string,int> levels;
    while(std::getline(input,line)) {
        string label,chrom,strand,extra;
        int64_t first,stop;
        std::istringstream ss(line);
        if (!(ss>>label>>chrom>>first>>stop>>strand) || (ss>>extra))
            throw runtime_error("Malformed annotation row");
        int tid=sam_hdr_name2tid(h,chrom.c_str());
        if(tid<0||first<1||stop<first||stop>sam_hdr_tid2len(h,tid)||(strand!="+"&&strand!="-"))
            throw runtime_error("SAF coordinates");
        auto& c=bed.at(tid);
        if(!c.empty()&&first-1<c.back().end)throw runtime_error("Overlapping annotation or unsorted input");
        int id=levels.emplace(label,levels.size()).first->second;
        if (id==int(counts.size())) counts.push_back({label,strand=="+"});
        if (counts.at(id).plus!=(strand=="+"))throw runtime_error("Mixed gene strands");
        c.push_back({first-1,stop,id});
    }
    if(counts.empty()||!input.eof())throw runtime_error("Truncated annotation");
}

int classify(bam1_t *r,const vector<Interval>& bed,bool& clipped,bool& insertion) {
    const auto& a=r->core;
    auto p=a.pos;
    int target=-1;
    auto cigar=bam_get_cigar(r);
    for (unsigned j=0;j<a.n_cigar;++j) {
        auto op=bam_cigar_op(cigar[j]);
        auto size=bam_cigar_oplen(cigar[j]);
        if(op==BAM_CREF_SKIP)return -1;
        if(op==BAM_CSOFT_CLIP)clipped=true;
        if(op==BAM_CINS)insertion=true;
        if(op==BAM_CMATCH||op==BAM_CEQUAL||op==BAM_CDIFF) {
            int found=at(bed,p,p+size);
            if(found<0||(target>=0&&target!=found))return -1;
            target=found;
        }
        if(bam_cigar_type(op)&2)p+=size;
    }
    return target;
}

int main(int argc,char **argv) {
    if(argc!=3)throw runtime_error("Arguments: annotation.saf sorted.bam");
    samFile* in=sam_open(argv[2],"r");
    if(!in)throw runtime_error("Missing BAM");
    sam_hdr_t *h=sam_hdr_read(in);
    if(!h)throw runtime_error("Missing header");
    vector<vector<Interval>> bed(sam_hdr_nref(h));
    vector<Counts> counts;
    load(argv[1],h,bed,counts);
    std::unordered_map<string,End> seen;
    bam1_t *r=bam_init1();
    int rc,tid=-1;
    int64_t rows=0,mapped=0,eligible=0,pairs=0,prior=-1;
    while((rc=sam_read1(in,h,r))>=0) {
        ++rows;
        const auto& a=r->core;
        auto flags=a.flag;
        if(flags&BAM_FUNMAP)continue;
        ++mapped;
        if(a.tid<tid||(a.tid==tid&&a.pos<prior))throw runtime_error("BAM must be coordinate sorted");
        prior=a.pos;
        if(a.tid!=tid) {tid=a.tid;seen.clear();}
        if(flags&(BAM_FMUNMAP|BAM_FSECONDARY|BAM_FSUPPLEMENTARY|BAM_FQCFAIL))continue;
        if(tid!=a.mtid||bed.at(tid).empty())continue;
        auto nh=bam_aux_get(r,"NH");
        if(!nh)throw runtime_error("Expected STAR NH tag");
        if(bam_aux2i(nh)!=1)continue;
        bool first=flags&BAM_FREAD1;
        if(first==bool(flags&BAM_FREAD2))throw runtime_error("Expected mate flag");
        bool clipped=false,insertion=false;
        int id=classify(r,bed.at(tid),clipped,insertion);
        if(id<0) continue;
        ++eligible;
        int plus=first==bool(flags&BAM_FREVERSE);
        string qname=bam_get_qname(r);
        auto it=seen.find(qname);
        if(it==seen.end()) {
            seen.emplace(qname,End{id,a.pos,a.mpos,bam_endpos(r),plus,a.qual,first,clipped,insertion});
            continue;
        }
        End mate=it->second;
        seen.erase(it);
        if(mate.first==first||mate.position!=a.mpos||mate.other!=a.pos)
            throw runtime_error("Mate name or coordinate mismatch");
        if(mate.id!=id||mate.orientation!=plus||std::max(mate.quality,int(a.qual))<30)continue;
        auto& row=counts.at(id);
        ++pairs;
        if(row.plus!=bool(plus)){++row.outcome[1];continue;}
        ++row.outcome[0];
        if(clipped||mate.clipped)++row.outcome[2];
        if(insertion||mate.insertion)++row.outcome[3];
        if(a.pos<mate.stop)++row.outcome[4];
        if(!(clipped||mate.clipped||insertion||mate.insertion))++row.outcome[5];
    }
    if(rc!=-1)throw runtime_error("BAM ended abnormally");
    bam_destroy1(r);sam_hdr_destroy(h);
    if(sam_close(in))throw runtime_error("Cannot close BAM");
    std::cout<<"GeneID\tsense\topposite\tsoft_clipped\tinsertion\toverlap\tno_clip_or_insertion\n";
    for (const auto& entry : counts) {
        std::cout<<entry.label;
        for (auto v : entry.outcome)std::cout<<'\t'<<v;
        std::cout<<'\n';
    }
    std::cout.flush();
    if(!std::cout)throw runtime_error("Cannot write counts");
    std::cerr<<rows<<'\t'<<mapped<<'\t'<<eligible<<'\t'<<pairs<<'\n';
}
