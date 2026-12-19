// investigations/granule_dna/oriented.cpp
// Reuse the independently checked exact C/T reference and partner match.
// Apply the same 64-base test at four disjoint groups of target cycles.
// Record physical endpoints in the direction of the converted strand.
#include "../tet_reference/code/full_map.cpp"
#include <array>
#include <stdexcept>
#include <unistd.h>

namespace {
constexpr int cycles=151;
constexpr int segment=64, step=25, nwin=4, span=segment+(nwin-1)*step;
constexpr int skip[2]={6,10};
constexpr int left0[2]={0,75};
static_assert(span==139,"139 cycles after end trimming");
void failif(bool problem,const string& cause){
    if(problem)throw runtime_error(cause);
}

struct Track {
    char seq[span],qual[span];
    Read primary;
    void assign(int mate,const char* bases,const char* phred){
        const int off=mate*cycles+skip[mate];
        if(!mate){
            memcpy(seq,bases+off,span);
            memcpy(qual,phred+off,span);
        }else{
            for(int j=0;j<span;j++){
                seq[j]=rev(bases[off+span-1-j]);
                qual[j]=phred[off+span-1-j];
            }
        }
        // The partner code reads bases 20..43 of the first block.
        primary.bases=seq+left0[mate];
        primary.quals=qual+left0[mate];
    }
};

struct Event {
    uint64_t value;
    unsigned char chrom;
};

struct Audit {
    uint64_t rows=0,n_pairs=0,inconsistent=0,overlap=0,disagree=0,events=0;
    uint64_t centered[2][nwin]={},exact[2][nwin]={},paired[2][nwin]={};
    void save(const string& name) const {
        ofstream f(name);
        f<<"pairs\tmeasured\tconflict\toverlap\tdisagree\tevents\tmate\tblock\tcentered\texact\tpaired\n";
        for(int m=0;m<2;m++)for(int b=0;b<nwin;b++)
            f<<rows<<'\t'<<n_pairs<<'\t'<<inconsistent<<'\t'<<overlap<<'\t'<<disagree<<'\t'
             <<events<<'\t'<<m+1<<'\t'<<b<<'\t'<<centered[m][b]<<'\t'<<exact[m][b]<<'\t'<<paired[m][b]<<'\n';
        f.close();failif(!f,"cannot write counters");
    }
};

// Keep each compatible call. In the output order, R1 precedes R2
// where both mates measure one CpG, enabling duplicate handling later.
void parse(FILE* input,int first,int last,const string& path,int examples){
    Audit a;
    array<ofstream,20> store;
    ofstream output(path+"/crosscheck.tsv");
    ofstream probes(path+"/probe.tab");
    failif(!output||!probes,"example output unavailable");
    for(int j=1;j<=19;j++){
        store[j].open(path+"/chr"+to_string(j)+".ev",ios::binary);
        failif(!store[j],"cannot write events");
    }
    char line[1024];
    Track r[2];
    array<Event,128> events;
    for(int id=first;id<=last;id++){
        failif(!fgets(line,sizeof line,input),"incomplete input at "+to_string(id));
        char* end=nullptr;
        auto row=strtoull(line,&end,10);
        failif(row!=unsigned(id)||*end!='\t',"unexpected row number");
        char* bases=end+1;
        failif(strlen(bases)!=4*cycles+2||bases[2*cycles]!='\t'||bases[4*cycles+1]!='\n',"read layout");
        if(id-first<examples)probes<<line;
        const char* phred=bases+2*cycles+1;
        for(int k=0;k<2;k++)r[k].assign(k,bases,phred);
        int count=0;
        int chr=-1,strand=-1,origin=-1,len0=-1;
        bool conflict=false;
        ++a.rows;
        for(int k=0;k<2;k++){
            const auto& track=r[k];
            int mapped=-1,knownChr=-1,knownStrand=-1,inferred=0;
            scan(track.seq,span,[&](uint64_t code,int mid){
                const int block=(mid-pre)/step;
                assert(block>=0 && block<nwin);
                const int b=k?nwin-1-block:block;
                const int from=step*block;
                const int q=track.qual[mid]-33;
                if(q<20)return;
                const auto& site=lookup(code);
                if(!site.chr)return;
                ++a.centered[k][b];
                const Ref& genome=ref[site.chr];
                const string& original=genome.oriented[site.strand];
                int pos=site.strand?int(original.size()-2-site.pos):int(site.pos);
                int start=pos-mid;
                assert(original[pos]=='C'&&original[pos+1]=='G');
                if(start+from<0 || start+from+segment>int(original.size()))return;
                // Validate this block even if another block already matched.
                for(int j=from;j<from+segment;j++){
                    char v=track.seq[j],g=original[start+j];
                    if(v=='N'||(g!=v&&!(g=='C'&&v=='T')))return;
                }
                ++a.exact[k][b];
                int len;
                if(mapped==start && knownChr==site.chr && knownStrand==site.strand)len=inferred;
                else{
                    // Reference coordinates of the first window on this mate,
                    // regardless of the block supplying the central cytosine.
                    len=partner(genome,site.strand,start+left0[k],k,r[1-k].primary);
                    mapped=start;knownChr=site.chr;knownStrand=site.strand;inferred=len;
                }
                if(len==0)return;
                assert(len>=74 && len<=1000);
                if(len<skip[k]+b*step+segment)return;
                int left=k?start+span+skip[1]-len:start-skip[0];
                if(left<0 || left+len>int(original.size()))return;
                int offset=pos-left;
                int cycle=skip[k]+(k?span-1-mid:mid);
                assert(offset>=0 && offset<len && offset==(k?len-cycle-1:cycle));
                int retained=track.seq[mid]=='C';
                ++a.paired[k][b];
                if(id-first<examples)output<<id<<'\t'<<k<<'\t'<<b<<'\t'<<int(site.chr)<<'\t'<<int(site.strand)
                  <<'\t'<<site.pos<<'\t'<<left<<'\t'<<len<<'\t'<<offset<<'\t'<<cycle<<'\t'<<q<<'\t'<<retained<<'\n';
                if(!count){
                    origin=left;strand=site.strand;chr=site.chr;len0=len;
                }else if(origin!=left||strand!=site.strand||chr!=site.chr||len0!=len)conflict=true;
                // >>11 uniquely identifies the dyad, its strand, and the
                // fragment endpoints within an autosome. Keep both mates
                // here so we can also recompute on each mate independently.
                uint64_t v=(uint64_t(site.pos)<<32)|(uint64_t(site.strand)<<31)|
                     (uint64_t(offset)<<21)|(uint64_t(len)<<11)|(retained<<10)|(k<<9)|(b<<7)|q;
                assert(q<128 && count<int(events.size()));
                events[count++]=Event{v,site.chr};
            });
        }
        if(!count)continue;
        if(conflict){++a.inconsistent;continue;}
        ++a.n_pairs;
        for(int j=0;j<count;j++){
            const auto& current=events[j];
            auto v=current.value;
            for(int other=0;other<j;other++)if((events[other].value>>11)==(v>>11)){
                assert((events[other].value^v)&(1<<9));
                ++a.overlap;a.disagree+=bool((events[other].value^v)&(1<<10));
            }
            store[current.chrom].write((char*)&v,8);++a.events;
        }
    }
    failif(fgetc(input)!=EOF||!feof(input),"unexpected trailing data");
    output.close();probes.close();
    failif(!output||!probes,"cannot close examples");
    for(int j=1;j<=19;j++){
        store[j].close();
        failif(!store[j],"cannot close events");
    }
    a.save(path+"/qc.tsv");
}
} // namespace

extern "C" void load_reference(const char* fa,const char* idx){
    reference(fa,idx);
}
extern "C" int analyze(int source,int first,int last,const char* path,int examples){
    FILE *f=fdopen(dup(source),"r");
    if(!f)return -1;
    setvbuf(f,nullptr,_IOFBF,1<<20);
    try{parse(f,first,last,path,examples);}
    catch(const exception& ex){
        cerr<<ex.what()<<endl;
        fclose(f);
        return -2;
    }
    return fclose(f);
}
