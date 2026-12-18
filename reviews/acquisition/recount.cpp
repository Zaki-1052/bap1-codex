// reviews/acquisition/recount.cpp
// Independent streaming intersection of positive-coverage rows in the 16 original Tabix exports.
// Write one compact record per occupied 500 bp window in the order of the input file names.
#include <htslib/tbx.h>
#include <htslib/hts.h>
#include <array>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;

constexpr int pools = 16;
constexpr int width = 500;

void require(bool expression, const string& why) {
    if (!expression) throw runtime_error(why);
}

struct Stream {
    htsFile* input;
    tbx_t* index;
    hts_itr_t* region;
    kstring_t row{0,0,nullptr};
    int seq;
    int32_t position = -1;
    uint64_t original = 0;
    double total, methyl, hydroxy;

    Stream(const string& file, int chr):seq(chr){
        input=hts_open(file.c_str(),"r");
        require(input!=nullptr,file);
        index=tbx_index_load(file.c_str());
        require(index!=nullptr,"no Tabix index "+file);
        string key=to_string(chr);
        region=tbx_itr_querys(index,key.c_str());
        require(region!=nullptr,"no chromosome "+key+" in "+file);
    }
    ~Stream(){
        tbx_itr_destroy(region);
        tbx_destroy(index);
        hts_close(input);
        free(row.s);
    }
    Stream(const Stream&)=delete;
    Stream& operator=(const Stream&)=delete;

    bool next(){
        while(true){
            int status=tbx_itr_next(input,index,region,&row);
            if(status==-1)return false;
            require(status>=0,"Tabix read error");
            const char *p=row.s, *end=row.s+row.l;
            array<int64_t,7> fields{};
            for(auto& value:fields) {
                auto conversion=from_chars(p,end,value);
                if(conversion.ec!=errc() || conversion.ptr>=end || *conversion.ptr!='\t' || value<0)
                    throw runtime_error("invalid field");
                p=conversion.ptr+1;
            }
            const auto [chr,start,modified,mc,hm,unmodified,depth]=fields;
            if(chr!=seq || start<1 || start-1<=position || start>INT32_MAX ||
               mc+hm>modified || modified+unmodified>depth || end-p!=1 || *p!='.')
                throw runtime_error("invalid coordinate, strand or call");
            ++original;
            position=static_cast<int32_t>(start-1);
            const int64_t denom=modified+unmodified;
            if(denom==0)continue;
            total=100.*modified/denom;
            methyl=100.*mc/denom;
            hydroxy=100.*hm/denom;
            return true;
        }
    }
};


struct Window {
    int32_t left=-1, n=0;
    array<double,pools*3> sum{};
    void append(const vector<unique_ptr<Stream>>& streams) {
        ++n;
        for(int j=0;j<pools;++j) {
            sum[3*j]+=streams[j]->total;
            sum[3*j+1]+=streams[j]->methyl;
            sum[3*j+2]+=streams[j]->hydroxy;
        }
    }
    void write(ofstream& out) const {
        if(n==0)return;
        array<float,pools*3> mean{};
        for(int j=0;j<pools*3;++j)mean[j]=static_cast<float>(sum[j]/n);
        out.write(reinterpret_cast<const char*>(&left),sizeof(left));
        out.write(reinterpret_cast<const char*>(&n),sizeof(n));
        out.write(reinterpret_cast<const char*>(mean.data()),sizeof(mean));
        if(!out)throw runtime_error("write failed");
    }
};


int main(int argc,char** argv) try {
    require(argc==3+pools,"Arguments are chromosome number, output, then 16 sample filenames");
    int chr=stoi(argv[1]);
    require(chr>=1 && chr<=19,"autosomes only");
    ofstream out(argv[2],ios::binary);
    require(static_cast<bool>(out),"cannot open output");
    vector<unique_ptr<Stream>> streams;
    int32_t target=-1;
    for(int j=3;j<argc;++j){
        streams.emplace_back(make_unique<Stream>(argv[j],chr));
        require(streams.back()->next(),"empty input");
        target=max(target,streams.back()->position);
    }
    // A position is counted if and only if it has a positive cytosine denominator in every file.
    Window current;
    int64_t observed=0,windows=0;
    bool ended=false;
    while(!ended) {
        int equal=0;
        for(auto& s:streams) {
            while(s->position<target){
                if(!s->next()){ended=true;break;}
            }
            if(ended)break;
            if(s->position>target){target=s->position;break;}
            ++equal;
        }
        if(equal!=pools)continue;
        const int32_t base=(target/width)*width;
        if(current.left!=base){
            current.write(out);
            current=Window{};
            current.left=base;
            ++windows;
        }
        current.append(streams);
        ++observed;
        ++target;
    }
    current.write(out);
    out.flush();
    require(static_cast<bool>(out) && observed>0,"stream failure");
    cout<<"chr"<<chr<<" shared sites "<<observed<<" bins "<<windows<<'\n';
    return 0;
} catch (const exception& e) {
    cerr<<"FAILED "<<e.what()<<'\n';
    return 1;
}
