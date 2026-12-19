// investigations/tet_reference/code/longmatch.cpp
// Verify each emitted hit in the original read and genome. Flag separately
// hits compatible with conversion over the full internal 64 bp.
#include <cassert>
#include <cstdint>
#include <fstream>
#include <algorithm>
#include <iostream>
#include <cstring>
#include <string>
#include <vector>
#include <zlib.h>
using namespace std;
struct Event {uint32_t pos,meta,read;};
vector<string> chromosome(23);
void verify(const string& prefix,const string& path){
    gzFile reads=gzopen(prefix.c_str(),"rb");assert(reads);
    gzbuffer(reads,1<<19);
    ifstream in(path+".calls",ios::binary);
    ofstream out(path+".strict",ios::binary);
    Event x; char h[256],s[256],sep[256],q[256];
    int n=0, ok=0, current=-1;
    while(in.read((char*)&x,sizeof(x))){
        while(current<(int)x.read){
            assert(gzgets(reads,h,256)&&gzgets(reads,s,256)&&gzgets(reads,sep,256)&&gzgets(reads,q,256));
            ++current;
        }
        int i=x.meta&255;
        const string& ref=chromosome.at(i);
        const int rev=(x.meta>>8)&1;
        const int off=x.meta>>16;
        assert(current==(int)x.read&&strlen(s)==77&&off>=25&&off<=49&&ref.substr(x.pos,2)=="CG");
        assert(((x.meta>>9)&1)==(s[off]=='C'));
        bool strict=true;
        for(int k=6;k<70;k++){
            const int pos=rev?int(x.pos)+1+off-k:int(x.pos)+k-off;
            char b=ref.at(pos);
            if(rev)b=b=='G'?'C':b=='C'?'G':b=='A'?'T':b=='T'?'A':'N';
            bool match=b==s[k] && b!='N';
            if(!match && !(b=='C' && s[k]=='T'))strict=false;
            if(k>=off-19 && k<=off+20)assert(match||(b=='T'&&s[k]=='C')||(b=='C'&&s[k]=='T'));
        }
        n++;ok+=strict;
        out.put(strict);
    }
    assert(in.eof() && n>0);gzclose(reads); out.close(); assert(out);
    cerr<<path<<" "<<n<<" hits verified "<<ok<<" strict"<<endl;
}
int main(int argc,char**argv){
    ifstream fasta(argv[1]);string s;
    int i=0;
    while(getline(fasta,s)){
        if(s[0]=='>'){i++;continue;}
        for(char b:s)chromosome.at(i)+=toupper(b);
    }
    assert(i==22);
    for(int k=2;k<argc;k+=2)verify(argv[k],argv[k+1]);
}
