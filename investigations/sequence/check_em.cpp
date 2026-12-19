// investigations/sequence/check_em.cpp
// Restrict the raw EM-seq diagnostic to published positive / negative control sequences.
// Independent mates must match the same converted representation of a control strand.
#include <htslib/kseq.h>
#include <zlib.h>
#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <array>
#include <unordered_map>
#include <algorithm>
#include <stdexcept>
#include <cctype>
#include <cstring>
#include <cstdint>
KSEQ_INIT(gzFile,gzread)
using std::string;
using std::vector;

constexpr int LEN=151, K=29;
struct Reference { string contig,bases; bool reverse,circular; };
struct Offset { int ref,start; };
struct Fragment { int ref,start,length,errors; };
vector<Reference> db;
std::unordered_map<uint64_t,Offset> index_map;
std::array<int,256> letters{};
std::array<char,256> complement{};

void require(bool flag,const string& msg){
    if(!flag) throw std::runtime_error(msg);
}
string rc(const string& s){
    string y=s;
    for (int i=0;i<(int)s.size();i++) y[i]=complement[(unsigned char)s[s.size()-1-i]];
    return y;
}
uint64_t code(const char *s){
    uint64_t k=0;
    for(int j=0;j<K;j++){
        int v=letters[(unsigned char)s[j]];
        if(v<0) return UINT64_MAX;
        k=4*k+v;
    }
    return k;
}
void reference(const char *file) {
    letters.fill(-1);
    letters['A']=0;letters['C']=letters['T']=1;letters['G']=2;
    complement.fill('N');
    complement['A']='T';complement['T']='A';complement['G']='C';complement['C']='G';
    gzFile fh=gzopen(file,"rb");
    require(fh,"reference access");
    kseq_t* s=kseq_init(fh);
    while(kseq_read(s)>=0){
        string name=s->name.s;
        if (name!="phage_lambda" && name!="plasmid_puc19c") continue;
        string seq=s->seq.s;
        bool circ=name=="plasmid_puc19c";
        require(seq.size()==(circ?2686u:48502u),"reference size");
        for(char &c:seq)c=(char)std::toupper((unsigned char)c);
        db.push_back(Reference{name,seq,false,circ});
        db.push_back(Reference{name,rc(seq),true,circ});
    }
    kseq_destroy(s);gzclose(fh);
    require(db.size()==4,"controls");
    for(int i=0;i<(int)db.size();i++){
        auto &ref=db[i];
        string seq=ref.bases+(ref.circular?ref.bases.substr(0,K-1):"");
        for(int j=0;j+K<=(int)seq.size();j++){
            auto a=code(seq.data()+j);
            if(a==UINT64_MAX) continue;
            auto p=index_map.emplace(a,Offset{i,j});
            if(!p.second)p.first->second.ref=-1;
        }
    }
}

// Unconverted and converted C supply identical seed codes. R2 offsets
// refer to its reverse complement.
Offset place(const string& s, bool mate2) {
    Offset chosen={-1,0};
    for(int pos: {10,48,86}){
        int offset=mate2?LEN-K-pos:pos;
        auto hit=index_map.find(code(s.data()+offset));
        if(hit==index_map.end()||hit->second.ref<0)continue;
        int i=hit->second.ref;
        int start=hit->second.start-offset;
        if(db[i].circular){
            int n=db[i].bases.size();
            start=(start+n)%n;
        }
        if(chosen.ref!=-1 && (i!=chosen.ref||start!=chosen.start))return {-1,0};
        chosen={i,start};
    }
    return chosen;
}
bool compatible(char ref,char read){return ref==read || (ref=='C'&&read=='T');}
bool check(const string& a,const string& b,Offset h,Offset l,Fragment& out){
    if(h.ref<0||l.ref!=h.ref)return false;
    auto &ref=db[h.ref];int n=ref.bases.size();
    int length=l.start-h.start+LEN;
    if(ref.circular)length=(length+n)%n;
    if(length<90||length>950||(!ref.circular && (h.start<0||h.start+length>n)))return false;
    int errs=0;
    for(int q=9;q<std::min(LEN-9,length-9);q++){
        errs+=!compatible(ref.bases[(h.start+q)%n],a[q]);
        errs+=!compatible(ref.bases[(h.start+length-1-q)%n],b[LEN-1-q]);
        if(errs>4)return false;
    }
    out=Fragment{h.ref,h.start,length,errs};return true;
}

// Keep both overlapping mates in this audit table with the fragment offset
// needed to remove the second copy at aggregation.
void calls(std::ostream& f,int id,const Fragment& h,const string& a,const string& qa,
           const string& b,const string& qb){
    auto &ref=db[h.ref];int n=ref.bases.size();
    for(int mate=1;mate<=2;mate++){
        for(int j=0;j<std::min(LEN,h.length);j++){
            int offset=mate==1?j:h.length-1-j;
            int p=(h.start+offset)%n;
            if(ref.bases[p]!='C'||(!ref.circular && p==n-1))continue;
            char base=mate==1?a[j]:b[LEN-1-j];
            if(base!='C'&&base!='T')continue;
            int quality=(int)(mate==1?qa[j]:qb[j])-33;
            bool cg=ref.bases[(p+1)%n]=='G';
            int base0=ref.reverse?n-1-p:p;
            f<<id<<'\t'<<ref.contig<<'\t'<<int(ref.reverse)<<'\t'<<h.start<<'\t'<<h.length<<'\t'<<h.errors
             <<'\t'<<mate<<'\t'<<j<<'\t'<<offset<<'\t'<<base0<<'\t'<<int(cg)<<'\t'<<int(base=='C')<<'\t'<<quality<<'\n';
        }
    }
}

int main(int argc,char** argv){
    require(argc==7,"control FASTA, R1 prefix, R2 prefix, run, pair count, output");
    reference(argv[1]);
    gzFile a=gzopen(argv[2],"rb"),b=gzopen(argv[3],"rb");
    require(a && b,"mate access");
    gzbuffer(a,512*1024);gzbuffer(b,512*1024);
    auto *r1=kseq_init(a);auto *r2=kseq_init(b);
    string record=string(argv[4])+".";
    int n=std::stoi(argv[5]);
    std::ofstream f(argv[6]);require(f.is_open(),"output");
    f<<"spot\tname\treverse\tstart\tlength\terrors\tmate\tcycle\toffset\tpos0\tcg\tretained\tphred\n";
    std::array<int,4> a1{},a2{},both{};
    for(int i=1;i<=n;i++){
        require(kseq_read(r1)==LEN && kseq_read(r2)==LEN,"read count or read length");
        require(r1->qual.l==LEN && r2->qual.l==LEN && !strcmp(r1->name.s,r2->name.s)
             && r1->name.s==record+std::to_string(i),"spot order mismatch");
        string left=r1->seq.s;
        Offset first=place(left,false);
        if(first.ref>=0)a1[first.ref]++;
        string right=rc(r2->seq.s);
        Offset second=place(right,true);
        if(second.ref>=0)a2[second.ref]++;
        Fragment h;
        if(check(left,right,first,second,h)){
            both[h.ref]++;
            calls(f,i,h,left,r1->qual.s,right,r2->qual.s);
        }
    }
    f.close();require(bool(f),"write failed");
    // Input prefixes end inside a gzip member by design. Only full, numbered
    // pairs above are used. The Python wrapper checks each prefix checksum.
    kseq_destroy(r1);kseq_destroy(r2);
    gzclose(a);gzclose(b);
    for(int i=0;i<4;i++)
        std::cout<<argv[4]<<'\t'<<n<<'\t'<<db[i].contig<<'\t'<<db[i].reverse<<'\t'
                 <<a1[i]<<'\t'<<a2[i]<<'\t'<<both[i]<<'\n';
    return 0;
}
