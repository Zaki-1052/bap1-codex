// investigations/noncg/code/control_match.cpp
// Count exact pUC19 word matches in both orientations in spike-independent reads
// and the canonical mouse reference. Never modify read or reference files.
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#include <cstring>
#include <stdexcept>
#include <zlib.h>
using namespace std;
constexpr unsigned K=31;
constexpr uint64_t MASK=(uint64_t(1)<<(2*K))-1;
constexpr size_t NBUCKETS=1<<18;
struct Word { uint64_t key; int pos; };
static array<unsigned char,256> codes;
static vector<Word> index_words[NBUCKETS];
static vector<uint64_t> depth;
static inline size_t bucket(uint64_t k) {return (k*0x9e3779b97f4a7c15ULL)>>(64-18);}
void make_index(string path){
    for(auto &x:codes) x=4;
    for(int i=0;i<4;i++){ codes[(unsigned)"ACGT"[i]]=i; codes[(unsigned)"acgt"[i]]=i; }
    ifstream fa(path);
    string s,l;
    bool found=false;
    while(getline(fa,l)){
        if(l.size()&&l[0]=='>'){found=(l==">plasmid_puc19c");}
        else if(found)s+=l;
    }
    if(s.size()!=2686)throw runtime_error("pUC19 length mismatch");
    depth.assign(s.size()-K+1,0);
    for(size_t p=0;p<depth.size();p++) {
        uint64_t f=0,r=0;
        for(unsigned i=0;i<K;i++){
            auto b=codes[(unsigned)s[p+i]];
            if(b>3)throw runtime_error("Ambiguous base");
            f=(f<<2)|b;
            r|=uint64_t(3-b)<<(2*i);
        }
        for(auto w:{f,r})index_words[bucket(w)].push_back({w,int(p)});
    }
}
struct Scanner {
    uint64_t word=0;
    size_t n_valid=0;
    uint64_t tot_words=0;
    uint64_t scan(const char* s) {
        uint64_t hits=0;
        while(*s){
            auto b=codes[(unsigned char)*s++];
            if(b>3) {n_valid=0;word=0;continue;}
            word=((word<<2)|b)&MASK;
            if(++n_valid<K)continue;
            ++tot_words;
            auto& words=index_words[bucket(word)];
            for(auto& hit:words)if(hit.key==word){++depth[hit.pos];++hits;}
        }
        return hits;
    }
};
struct Read {
    char header[2048],seq[2048],q[2048],plus[2048];
    bool load(gzFile f){
        if(!gzgets(f,header,2048))return false;
        if(!gzgets(f,seq,2048)||!gzgets(f,plus,2048)||!gzgets(f,q,2048)||strlen(seq)!=strlen(q)||*header!='@'||*plus!='+')
           throw runtime_error("bad or truncated FASTQ");
        return true;
    }
};
int main(int argc,char** argv){
    if(argc!=4&&argc!=6)throw runtime_error("Usage: controls.fa prefix mm10.fa OR controls.fa prefix r1.fq.gz r2.fq.gz scratch_hits.tsv");
    make_index(argv[1]);
    string out(argv[2]);
    Scanner sc;
    uint64_t pairs=0,hits1=0,hits2=0,both=0,any=0;
    if(argc==4){
        ifstream ref(argv[3]);
        string line;
        if(!ref)throw runtime_error("missing reference");
        while(getline(ref,line)){
            if(line.size()&&line[0]=='>'){sc.word=0;sc.n_valid=0;}
            else any+=sc.scan(line.c_str());
        }
        if(!ref.eof()||sc.tot_words<2300000000ULL)throw runtime_error("incomplete reference");
    } else {
        gzFile f=gzopen(argv[3],"rb"),g=gzopen(argv[4],"rb");
        if(!f||!g)throw runtime_error("missing FASTQ");
        gzbuffer(f,1<<19);gzbuffer(g,1<<19);
        Read a,b;
        ofstream saved(argv[5]);
        while(a.load(f)) {
            if(!b.load(g))throw runtime_error("missing mate");
            pairs++;
            const auto as=strcspn(a.header," \t/");
            if(as!=strcspn(b.header," \t/")||strncmp(a.header,b.header,as)) throw runtime_error("unpaired reads");
            const auto ha=sc.scan(a.seq),hb=sc.scan(b.seq);
            if(ha||hb) {
                hits1+=(ha>0); hits2+=(hb>0); both+=(ha>0&&hb>0); any++;
                a.seq[strcspn(a.seq,"\r\n")]=b.seq[strcspn(b.seq,"\r\n")]=0;
                saved<<pairs<<'\t'<<ha<<'\t'<<hb<<'\t'<<a.seq<<'\t'<<b.seq<<'\n';
            }
        }
        if(b.load(g)||!gzeof(f)||!gzeof(g)||!saved.good())throw runtime_error("incomplete FASTQ");
        if(gzclose(f)!=Z_OK||gzclose(g)!=Z_OK)throw runtime_error("FASTQ close error");
    }
    ofstream summary(out+".summary.tsv"),matches(out+".matches.tsv");
    summary<<"pairs\tvalid_words\tR1\tR2\tboth\tany\n"<<pairs<<'\t'<<sc.tot_words<<'\t'<<hits1<<'\t'<<hits2<<'\t'<<both<<'\t'<<any<<'\n';
    matches<<"start\tn_word_matches\n";
    for(size_t i=0;i<depth.size();i++) matches<<i<<'\t'<<depth[i]<<'\n';
    cout<<out<<" pairs "<<pairs<<" matches "<<any<<endl;
    return 0;
}
