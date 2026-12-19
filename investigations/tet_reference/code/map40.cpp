// investigations/tet_reference/code/map40.cpp
// Exact unique mapping at the 40 bases surrounding a CpG after C -> T.
// Base-3 encoding is injective for 40 residues. Include TG in uniqueness pass.
// A single mismatching read base outside the converted alphabet can still
// misassign a read. These counts provide a limited audit, not full alignment.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#include <zlib.h>
using namespace std;
constexpr int len=40, pre=19;
constexpr uint64_t three39=4052555153018976267ULL;
struct Site {
    uint64_t key; uint32_t pos; uint8_t chr,strand,hits,reserved;
};
static_assert(sizeof(Site)==16);
constexpr unsigned mask=(1U<<27)-1;
vector<Site> tab(mask+1);
Site& lookup(uint64_t key){
    unsigned i=(key*11400714819323198485ULL)>>(64-27);
    while(tab[i].chr && tab[i].key!=key)i=(i+1)&mask;
    return tab[i];
}
uint8_t digit[256];
char rev(char c){
    switch(c){case 'A':return 'T';case 'C':return 'G';case 'G':return 'C';case 'T':return 'A';default:return 'N';}
}
template<class Action>
inline void scan(const char* seq,int n,Action record) {
    uint64_t code=0;
    int run=0;
    for(int j=0;j<n;j++){
        uint8_t d=digit[(unsigned char)seq[j]];
        if(d==3){code=0; run=0;continue;}
        if(run>=len)code-=three39*digit[(unsigned char)seq[j-len]];
        code=3*code+d;
        if(++run>=len){
            int mid=j-20;
            if(seq[mid+1]=='G' && (seq[mid]=='T'||seq[mid]=='C'))
                record(code,mid);
        }
    }
}
void indexRef(const string& fa,const string& idx){
    for(int pass=0;pass<2;pass++){
        ifstream file(fa); assert(file);
        string header,seq,line;
        int num=0;
        while(getline(file,header)){
            assert(!header.empty() && header[0]=='>');
            ++num;
            assert(header==">chr"+(num<=19?to_string(num):string(1,"XYM"[num-20])));
            seq.clear();
            while(file.peek()!=EOF && file.peek()!='>'){
                getline(file,line);
                for(char b:line)seq+=toupper(b);
            }
            for(int strand=0;strand<2;strand++){
                if(strand){reverse(seq.begin(),seq.end()); transform(seq.begin(),seq.end(),seq.begin(),rev);}
                scan(seq.data(),seq.size(),[&](uint64_t key,int mid){
                    if(pass==0){
                        if(seq[mid]!='C'||num>19)return;
                        uint32_t pos=strand ? seq.size()-mid-2 : mid;
                        lookup(key)=Site{key,pos,uint8_t(num),uint8_t(strand),0,0};
                    }else{
                        Site& s=lookup(key); if(s.chr && s.hits<2)++s.hits;
                    }
                });
            }
            cerr<<"pass "<<pass<<" "<<header<<" "<<seq.size()<<endl;
        }
        assert(num==22);
    }
    ofstream out(idx,ios::binary);
    int n=0;
    for(auto& s:tab)if(s.chr){
        assert(s.hits>=1);
        if(s.hits==1){out.write((char*)&s,sizeof(s));n++;}
    }
    out.close();assert(out); cerr<<n<<" unique autosomal strand positions"<<endl;
}
void alignReads(const string& idx,const char* file,const char* path,int n){
    ifstream in(idx,ios::binary);
    Site site;
    while(in.read((char*)&site,sizeof(site))){
        assert(site.chr>=1 && site.chr<=19 && site.hits==1); lookup(site.key)=site;
    }
    assert(in.eof());
    ofstream out(path,ios::binary);
    vector<uint32_t> seen(mask+1,0);
    auto reads=gzopen(file,"rb");assert(reads);
    gzbuffer(reads,1<<19);
    int matches=0,unique=0,calls=0;
    char h[256],s[256],sep[256],q[256];
    for(int i=0;i<n;i++){
        assert(gzgets(reads,h,sizeof h)&&gzgets(reads,s,sizeof s)&&gzgets(reads,sep,sizeof sep)&&gzgets(reads,q,sizeof q));
        assert(h[0]=='@'&&sep[0]=='+'&&strlen(s)==77&&strlen(q)==77);
        scan(s+6,64,[&](uint64_t k,int mid){
            if(q[mid+6]<53)return;
            Site& x=lookup(k);
            if(x.chr==0)return;
            matches++;
            uint32_t bit=1U<<(mid-pre);
            bool first=(seen[&x-tab.data()]&bit)==0;
            seen[&x-tab.data()]|=bit;
            int call=s[mid+6]=='C';
            unique+=first;calls+=first&&call;
            uint32_t ev[3]={x.pos,uint32_t(x.chr)+(x.strand<<8)+(call<<9)+(first<<10)+((mid+6)<<16),uint32_t(i)};
            out.write((char*)ev,sizeof(ev));
        });
    }
    gzclose(reads);out.close();assert(out);
    cerr<<file<<" reads "<<n<<" hits "<<matches<<" first "<<unique<<" C "<<calls<<endl;
}
int main(int argc,char**argv){
    fill(digit,digit+256,3);digit['A']=0;digit['G']=1;digit['T']=digit['C']=2;
    if(argc==3)indexRef(argv[1],argv[2]);
    else{assert(argc==5);alignReads(argv[1],argv[2],argv[3],stoi(argv[4]));}
}
