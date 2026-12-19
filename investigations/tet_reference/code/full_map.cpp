// investigations/tet_reference/code/full_map.cpp
// Stream coordinate events from unaligned public FASTQ pairs.
// Reuse the exact 40-mer index and lookup from the prefix audit.
#define main prefix_audit_main
#include "map40.cpp"
#undef main
#include <cmath>
#include <ctime>

struct Ref {
    string oriented[2],converted[2];
};
Ref ref[20];
void reference(const char* filename,const char* idx){
    fill(digit,digit+256,3);digit['A']=0;digit['G']=1;digit['T']=digit['C']=2;
    ifstream in(idx,ios::binary);
    int n=0;
    Site site;
    while(in.read((char*)&site,sizeof(site))){
        assert(site.chr>=1&&site.chr<=19&&site.hits==1);
        lookup(site.key)=site;
        ++n;
    }
    assert(in.eof()&&n==34252436);
    cerr<<"Loaded "<<n<<" unique CpG strand keys "<<time(nullptr)<<endl;
    ifstream fa(filename);string s;
    int i=0;
    while(getline(fa,s)){
        if(s[0]=='>'){++i;if(i>19)break;assert(s==">chr"+to_string(i));continue;}
        for(char b:s)ref[i].oriented[0]+=toupper(b);
    }
    assert(i==20);
    for(int k=1;k<=19;k++){
        Ref& a=ref[k];
        a.oriented[1].resize(a.oriented[0].size());
        transform(a.oriented[0].rbegin(),a.oriented[0].rend(),a.oriented[1].begin(),rev);
        for(int j=0;j<2;j++){
            a.converted[j]=a.oriented[j];
            replace(a.converted[j].begin(),a.converted[j].end(),'C','T');
        }
    }
    cerr<<"Genome loaded "<<time(nullptr)<<endl;
}

struct Read {
    char seq[256],q[256],h[256],plus[256];
    char* bases;
    char* quals;
    bool valid;
    void get(int mate,const char* source,const char* quality){
        // SRA row is two biological reads of the same fixed length. Retain
        // the same cycles in both read lengths.
        memcpy(seq,source,76);
        memcpy(q,quality,76);
        if(mate==1){
            reverse(q+10,q+74);
            reverse(seq+10,seq+74);
            transform(seq+10,seq+74,seq+10,rev);
        }
        bases=seq+(mate?10:6);
        quals=q+(mate?10:6);
        valid=memchr(bases,'N',64)==nullptr;
    }
};

// A unique 24-mer from the opposite mate supplies a physical endpoint.
// R1 [6,70), reverse-complemented R2 [10,74) in raw-cycle coordinates.
// On the oriented converted chromosome their starts differ by insert-80.
int partner(const Ref& g,int strand,int start,int mate,const Read &other){
    char seq[24];
    for(int k=0;k<24;k++){
        char b=other.bases[k+20];
        if(b=='N')return 0;
        seq[k]=b=='C'?'T':b;
    }
    int lo=start+(mate?-920:-6)+20,hi=start+(mate?6:920)+20;
    const auto& converted=g.converted[strand];
    lo=max(lo,0);hi=min(hi,int(converted.size())-24);
    if(hi<lo)return 0;
    const char *p=converted.data()+lo,*end=converted.data()+hi+24;
    const char *hit=(char*)memmem(p,end-p,seq,24);
    if(hit==nullptr||memmem(hit+1,end-hit-1,seq,24))return 0;
    int other_start=hit-converted.data()-20;
    int delta=other_start-start;
    return 80+(mate?-delta:delta);
}

int main(int argc,char**argv){
#ifdef TET_QC_RESCAN
    assert(argc==8);
    vector<string> controls;
    ifstream defs(argv[7]);
    string word;
    while(getline(defs,word)){assert(word.size()==30);controls.push_back(word);}
    assert(controls.size()==10);
    ofstream spike(string(argv[6])+"/controls.bin",ios::binary);
#else
    assert(argc==7);
#endif
    const string acc(argv[1]);
    int cycles=stoi(argv[2]);
    uint64_t n=stoull(argv[3]);
    assert(cycles==76||cycles==151);
    reference(argv[4],argv[5]);
    ofstream out[20];
    for(int ch=1;ch<=19;ch++)out[ch].open(string(argv[6])+"/chr"+to_string(ch)+".ev",ios::binary);
    Read r[2];
    uint64_t cnt[2][4]={};
    char line[1024];
    setvbuf(stdin,nullptr,_IOFBF,1<<20);
    for(uint64_t id=1;id<=n;id++){
        assert(fgets(line,sizeof line,stdin));
        char* end; uint64_t row=strtoull(line,&end,10);
        assert(row==id && *end=='\t');
        const char* seq=end+1;
        assert(seq[2*cycles]=='\t');
        const char* qual=seq+2*cycles+1;
        assert(qual[2*cycles]=='\n' && qual[2*cycles+1]==0);
        r[0].get(0,seq,qual);
        r[1].get(1,seq+cycles,qual+cycles);
        unsigned block=(id-1)*16/n;
#ifdef TET_QC_RESCAN
        // Sequence controls at their modal starting position. Identity
        // determined entirely in the reduced alphabet.
        if(r[0].seq[15]=='T'||r[0].seq[15]=='C'){
            char fragment[30];
            for(int h=0;h<30;h++){
                char b=r[0].seq[15+h];fragment[h]=b=='C'?'T':b;
            }
            for(unsigned z=0;z<controls.size();z++)if(!memcmp(fragment,controls[z].c_str(),30)){
                spike.put(z);spike.put(block);spike.put(id<=7000000);
                spike.write(r[0].seq,60);spike.write(r[0].q,60);
            }
        }
#endif
        for(int k=0;k<2;k++){
            const auto& v=r[k]; if(!v.valid)continue;
            ++cnt[k][0];
            int previous=-1,chr=0,strand=0,ins=0;
            scan(v.bases,64,[&](uint64_t key,int mid){
#ifndef TET_QC_RESCAN
                if(v.quals[mid]<53)return;
#endif
                const auto& s=lookup(key);
                if(!s.chr)return;
                ++cnt[k][1];
                const Ref& g=ref[s.chr];
                const auto& seq=g.oriented[s.strand];
                const int pos=s.strand?int(seq.size()-s.pos-2):int(s.pos);
                const int start=pos-mid;
                if(start<0||start+64>int(seq.size()))return;
                assert(seq[pos]=='C'&&seq[pos+1]=='G');
                if(start!=previous||chr!=s.chr||strand!=s.strand){
                    for(int j=0;j<64;j++){
                        char b=v.bases[j],a=seq[start+j];
                        if(a!=b&&!(a=='C'&&b=='T'))return;
                    }
                    // Any 64-bp accepted sequence contains a globally unique
                    // converted 40-mer, so all accepted calls must agree.
                    assert(previous==-1);
                    previous=start;chr=s.chr;strand=s.strand;
                    ins=partner(g,strand,start,k,r[1-k]);
                    assert(ins==0||(ins>=74&&ins<=1000));
                }
                ++cnt[k][2];cnt[k][3]+=(ins!=0);
                uint64_t meta=(uint32_t(s.strand)<<31)|(uint32_t(k)<<30)|((mid-19)<<25)|(ins<<15)|(block<<11)|((v.bases[mid]=='C')<<10);
#ifdef TET_QC_RESCAN
                assert(v.quals[mid]>=33&&v.quals[mid]<127);
                meta|=uint64_t(v.quals[mid]-33);
#endif
                uint64_t event=(uint64_t(s.pos)<<32)|meta;
                out[chr].write((char*)&event,sizeof(event));
            });
        }
        if(id==7000000 || id%5000000==0)cerr<<time(nullptr)<<" "<<id<<" spots, "<<cnt[0][2]<<" R1, "<<cnt[1][2]<<" R2 exact calls"<<endl;
    }
    assert(fgetc(stdin)==EOF&&feof(stdin));
#ifdef TET_QC_RESCAN
    spike.close();assert(spike);
#endif
    for(int i=1;i<=19;i++){out[i].close();assert(out[i]);}
    for(int k=0;k<2;k++)cerr<<acc<<" mate "<<k+1<<" "<<n<<" spots "<<cnt[k][0]<<" N-free "<<cnt[k][1]<<" centered "<<cnt[k][2]<<" exact "<<cnt[k][3]<<" paired"<<endl;
}
