// investigations/tet_reference/code/quality.cpp
// First 7M R1 in each run, same unique directional match, arbitrary base qualities.
#define main prefix_audit_main
#include "map40.cpp"
#undef main
int main(int argc,char** argv){
    assert(argc==5);
    fill(digit,digit+256,3);digit['A']=0;digit['G']=1;digit['T']=digit['C']=2;
    ifstream in(argv[1],ios::binary);
    int n=0;Site site;
    while(in.read((char*)&site,sizeof(site))){
        assert(site.chr>=1&&site.chr<=19&&site.hits==1);
        lookup(site.key)=site;
        ++n;
    }
    assert(n==34252436&&in.eof());
    string genome[20],s;
    ifstream fa(argv[2]);
    ifstream fai(string(argv[2])+".fai");
    for(int j=1;j<=19;j++){string name;int bases;fai>>name>>bases;getline(fai,s);assert(name==">chr"+to_string(j)||name=="chr"+to_string(j)); genome[j].reserve(bases);}
    int chr=0;
    while(getline(fa,s)){
        if(s[0]=='>'){
            chr++;
            if(chr==20)break;
            assert(s==">chr"+to_string(chr));continue;
        }
        for(char b:s)genome[chr]+=toupper(b);
    }
    assert(chr==20);
    ofstream out(argv[4],ios::binary);
    char header[256],r[1024],q[256],sep[256];
    bool vdb=string(argv[3])=="vdb";
    gzFile f=nullptr;
    if(!vdb){ f=gzopen(argv[3],"rb"); assert(f);gzbuffer(f,1<<19);}
    int count=0,passed=0;
    for(uint32_t i=0;i<7000000;i++){
        char *read,*quality;
        if(vdb){
            assert(fgets(r,sizeof r,stdin));
            char* end;assert(strtoull(r,&end,10)==i+1&&*end=='\t');
            read=end+1;quality=read+303;assert(read[302]=='\t'&&quality[302]=='\n');
        }else{
            assert(gzgets(f,header,sizeof header)&&gzgets(f,r,sizeof r)&&gzgets(f,sep,sizeof sep)&&gzgets(f,q,sizeof q));
            assert(strlen(r)==77&&strlen(q)==77);read=r;quality=q;
        }
        if(memchr(read+6,'N',64))continue;
        scan(read+6,64,[&](uint64_t key,int mid){
            const Site& z=lookup(key);
            if(!z.chr)return;
            int offset=mid+6;
            for(int j=6;j<70;j++){
                int pos=z.strand?int(z.pos)+1+offset-j:int(z.pos)+j-offset;
                char a=genome[z.chr].at(pos);if(z.strand)a=rev(a);
                if(a!=read[j]&&!(a=='C'&&read[j]=='T'))return;
            }
            int call=read[offset]=='C',qa=quality[offset]-33;
            assert(qa>=0&&qa<94);
            uint32_t flags=z.chr|(z.strand<<8)|(call<<9)|(offset<<16)|(uint32_t(qa)<<24);
            uint32_t event[3]={z.pos,flags,i};
            out.write((char*)event,sizeof(event));
            count++;passed+=qa>=20;
        });
    }
    if(vdb){assert(fgetc(stdin)==EOF&&feof(stdin));}else gzclose(f);
    out.close();assert(out);
    cerr<<"all exact "<<count<<", passed Q20 "<<passed<<endl;
}
