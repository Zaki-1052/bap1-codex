// investigations/local_rna/tile_counts.cpp
// Count unique stranded RNA fragments and their union of aligned reference bases on fixed genomic tiles.
#include <htslib/sam.h>
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <unordered_map>
#include <stdexcept>
#include <vector>
using namespace std;
constexpr int BIN=250, TILE=500, HALFWIDTH=2000, NBIN=16;
using Interval=pair<int,int>;

struct Site { int id,start; };
struct End {
    int pos,mpos;
    bool first,plus;
    vector<Interval> blocks;
    vector<int> jends;
};

struct Totals {
    int64_t rows=0, eligible=0, paired=0, single=0, inconsistent=0, chr_fragments=0, duplicate_flag=0;
    size_t max_pending=0;
};

struct Counts {
    vector<array<int32_t,2>> base,fragments,junctions;
    void initialize(int size) {
        base.assign((size+BIN-1)/BIN,{0,0});
        fragments.assign((size+TILE-1)/TILE,{0,0});
        junctions.assign(fragments.size(),{0,0});
    }
};

void load(const string& path, sam_hdr_t* h, vector<vector<Site>>& targets) {
    ifstream f(path);
    string line;
    if (!getline(f,line) || line!="id\tchrom\tstart")throw runtime_error("Bad site header");
    int n=0;
    while (getline(f,line)) {
        istringstream ss(line);
        Site s;
        string chrom;
        if(!(ss>>s.id>>chrom>>s.start))throw runtime_error("Bad site row");
        int tid=sam_hdr_name2tid(h,chrom.c_str());
        if(tid<0 || s.start%TILE || s.start<HALFWIDTH ||
           s.start+TILE/2+HALFWIDTH>sam_hdr_tid2len(h,tid) || s.id!=n)
            throw runtime_error("Bad site geometry");
        targets.at(tid).push_back(s);
        ++n;
    }
    if(!f.eof()||n==0)throw runtime_error("Empty or truncated sites");
}

bool usable(bam1_t* r) {
    const auto& c=r->core;
    int flag=c.flag;
    if(flag&(BAM_FUNMAP|BAM_FMUNMAP|BAM_FSECONDARY|BAM_FSUPPLEMENTARY|BAM_FQCFAIL))return false;
    if(!(flag&BAM_FPAIRED)||bool(flag&BAM_FREAD1)==bool(flag&BAM_FREAD2)
       || c.tid!=c.mtid || c.qual<30)return false;
    auto nh=bam_aux_get(r,"NH");
    return nh && bam_aux2i(nh)==1;
}

End record(bam1_t* r) {
    const auto& c=r->core;
    bool first=c.flag&BAM_FREAD1;
    bool plus=first==bool(c.flag&BAM_FREVERSE);
    End end{int(c.pos),int(c.mpos),first,plus,{},{}};
    int p=c.pos;
    auto* cigar=bam_get_cigar(r);
    for(unsigned i=0;i<c.n_cigar;i++) {
        auto op=bam_cigar_op(cigar[i]);
        int n=bam_cigar_oplen(cigar[i]);
        if(op==BAM_CMATCH||op==BAM_CEQUAL||op==BAM_CDIFF)end.blocks.emplace_back(p,p+n);
        if(op==BAM_CREF_SKIP && i>0 && i+1<c.n_cigar) {
            unsigned a=bam_cigar_op(cigar[i-1]), b=bam_cigar_op(cigar[i+1]);
            auto aligned=[](unsigned o){return o==BAM_CMATCH||o==BAM_CEQUAL||o==BAM_CDIFF;};
            if(aligned(a)&&aligned(b)&&bam_cigar_oplen(cigar[i-1])>=8&&bam_cigar_oplen(cigar[i+1])>=8) {
                end.jends.push_back(p);
                end.jends.push_back(p+n);
            }
        }
        if(bam_cigar_type(op)&2)p+=n;
    }
    if(p!=bam_endpos(r))throw runtime_error("CIGAR/reference inconsistency");
    return end;
}

void accumulate(End& e, Counts& counts, Totals& totals) {
    if(e.blocks.empty())return;
    sort(e.blocks.begin(),e.blocks.end());
    int idx=0;
    for(size_t i=1;i<e.blocks.size();++i) {
        if(e.blocks[i].first<=e.blocks[idx].second)
            e.blocks[idx].second=max(e.blocks[idx].second,e.blocks[i].second);
        else e.blocks[++idx]=e.blocks[i];
    }
    int strand=e.plus?0:1;
    int last_tile=-1;
    for(int i=0;i<=idx;++i) {
        const auto [a,b]=e.blocks[i];
        if(a<0||b<=a||size_t((b-1)/BIN)>=counts.base.size())throw runtime_error("Block outside chromosome");
        for(int bin=a/BIN; bin<=(b-1)/BIN; ++bin) {
            int covered=min(b,(bin+1)*BIN)-max(a,bin*BIN);
            auto& cell=counts.base[bin][strand];
            if(INT32_MAX-cell<covered)throw runtime_error("Base count overflow");
            cell+=covered;
        }
        // A fragment can be observed at multiple tiles when its aligned bases visit them,
        // but its contribution to any one tile is at most one.
        for(int tile=max(a/TILE,last_tile+1);tile<=(b-1)/TILE;++tile)counts.fragments[tile][strand]++;
        last_tile=(b-1)/TILE;
    }
    vector<int> junction_tiles;
    for(int end:e.jends) {
        if(end>=0&&size_t(end/TILE)<counts.junctions.size())junction_tiles.push_back(end/TILE);
    }
    sort(junction_tiles.begin(),junction_tiles.end());
    junction_tiles.erase(unique(junction_tiles.begin(),junction_tiles.end()),junction_tiles.end());
    for(int tile:junction_tiles)counts.junctions[tile][strand]++;
    ++totals.chr_fragments;
}

void finish(int tid, const vector<vector<Site>>& targets, Counts& counts, Totals& stats,
            unordered_map<string,End>& pending, ostream& out) {
    if(tid<0||targets[tid].empty()) {pending.clear();return;}
    for(auto& p:pending){accumulate(p.second,counts,stats);++stats.single;}
    pending.clear();
    for(const Site& s:targets[tid]) {
        int tile=s.start/TILE,mid=(s.start+TILE/2)/BIN;
        // Binary int32 layout: site ID, 2 exact fragment counts, 2 junction-endpoint fragment counts,
        // then 16 base counts on the + strand and 16 on the − strand.
        array<int32_t,5+2*NBIN> row{};
        row[0]=s.id;
        for(int st=0;st<2;++st) {
            row[1+st]=counts.fragments.at(tile)[st];
            row[3+st]=counts.junctions.at(tile)[st];
            for(int j=0;j<NBIN;++j)row[5+st*NBIN+j]=counts.base.at(mid-NBIN/2+j)[st];
        }
        out.write(reinterpret_cast<const char*>(row.data()),row.size()*sizeof(int32_t));
        if(!out)throw runtime_error("Failed binary output");
    }
}

int main(int argc,char** argv) {
    if(argc!=4)throw runtime_error("Arguments: sites.tsv file.bam output.bin");
    samFile* in=sam_open(argv[2],"r");
    if(!in)throw runtime_error("Missing BAM");
    sam_hdr_t* h=sam_hdr_read(in);
    if(!h)throw runtime_error("Missing BAM header");
    vector<vector<Site>> targets(sam_hdr_nref(h));
    load(argv[1],h,targets);
    ofstream out(argv[3],ios::binary);
    if(!out)throw runtime_error("Failed open output");
    bam1_t* r=bam_init1();
    unordered_map<string,End> pending;
    Counts counts;
    Totals totals;
    int rc,tid=-1,prior=-1;
    while((rc=sam_read1(in,h,r))>=0) {
        ++totals.rows;
        const auto& c=r->core;
        if(c.flag&BAM_FUNMAP)continue;
        if(c.tid<tid||(c.tid==tid && c.pos<prior))throw runtime_error("Expected coordinate sorted BAM");
        prior=c.pos;
        if(c.tid!=tid) {
            finish(tid,targets,counts,totals,pending,out);
            tid=c.tid;
            if(!targets[tid].empty())counts.initialize(sam_hdr_tid2len(h,tid));
        }
        if(targets[tid].empty()||!usable(r))continue;
        ++totals.eligible;
        if(c.flag&BAM_FDUP)++totals.duplicate_flag;
        string qname=bam_get_qname(r);
        End e=record(r);
        auto p=pending.find(qname);
        if(p==pending.end()) {
            pending.emplace(move(qname),move(e));
            totals.max_pending=max(totals.max_pending,pending.size());
            continue;
        }
        End& before=p->second;
        if(before.first==e.first||before.pos!=e.mpos||before.mpos!=e.pos||before.plus!=e.plus)
            ++totals.inconsistent;
        else {
            e.blocks.insert(e.blocks.end(),before.blocks.begin(),before.blocks.end());
            e.jends.insert(e.jends.end(),before.jends.begin(),before.jends.end());
            accumulate(e,counts,totals);
            ++totals.paired;
        }
        pending.erase(p);
    }
    if(rc!=-1)throw runtime_error("BAM read failure");
    finish(tid,targets,counts,totals,pending,out);
    out.flush();
    if(!out)throw runtime_error("Truncated output");
    std::cerr<<totals.rows<<'\t'<<totals.eligible<<'\t'<<totals.paired<<'\t'<<totals.single<<'\t'
        <<totals.inconsistent<<'\t'<<totals.chr_fragments<<'\t'<<totals.duplicate_flag<<'\t'<<totals.max_pending<<"\n";
    bam_destroy1(r);sam_hdr_destroy(h);
    if(sam_close(in)!=0)throw runtime_error("BAM close failure");
}
