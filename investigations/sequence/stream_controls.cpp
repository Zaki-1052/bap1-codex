// investigations/sequence/stream_controls.cpp
// Same reduced-alphabet control scan for the public SRA export. Check the spot
// number and lengths of both biological reads before including an observation.
#define main partial_reader_main
#include "check_em.cpp"
#undef main
#include <cstdlib>

int main(int argc,char** argv) {
    require(argc==6,"control FASTA, run, first spot, last spot, output stem");
    reference(argv[1]);
    std::ios::sync_with_stdio(false);std::cin.tie(nullptr);
    const string run=argv[2],stem=argv[5];
    const int start=std::stoi(argv[3]),end=std::stoi(argv[4]);
    require(end>start && start>0,"invalid range");
    std::ofstream out(stem+".tsv"),fa(stem+"_1.fq"),fb(stem+"_2.fq"),probe(stem+".probe");
    require(out && fa && fb && probe,"destination error");
    out<<"spot\tname\treverse\tstart\tlength\terrors\tmate\tcycle\toffset\tpos0\tcg\tretained\tphred\n";
    std::array<int,4> h1{},h2{},both{};
    string line;
    int expected=start;
    while(std::getline(std::cin,line)){
        char *stop=nullptr;
        long i=std::strtol(line.c_str(),&stop,10);
        require(i==expected && i<=end && stop!=line.data() && *stop=='\t',"nonconsecutive spot");
        const char *first=stop+1;
        require(line.data()+line.size()-first==4*LEN+1 && first[2*LEN]=='\t',"unexpected lengths");
        const char *q=first+2*LEN+1;
        if (i-start<1024)probe<<line<<'\n';
        string a(first,LEN),mate2(first+LEN,LEN),b=rc(mate2);
        Offset left=place(a,false);
        Offset right=place(b,true);
        if (left.ref>=0)h1[left.ref]++;
        if (right.ref>=0)h2[right.ref]++;
        if (left.ref>=0||right.ref>=0){
            string qa(q,LEN),qb(q+LEN,LEN);
            string header="@"+run+"."+std::to_string(i)+"\n";
            fa<<header<<a<<"\n+\n"<<qa<<'\n';
            fb<<header<<mate2<<"\n+\n"<<qb<<'\n';
            Fragment h;
            if(check(a,b,left,right,h)){
                both[h.ref]++;
                calls(out,i,h,a,qa,b,qb);
            }
        }
        ++expected;
    }
    require(expected==end+1,"incomplete VDB export");
    out.close();fa.close();fb.close();probe.close();
    require(out && fa && fb && probe,"close failed");
    for(int i=0;i<4;i++)
        std::cout<<run<<'\t'<<end-start+1<<'\t'<<db[i].contig<<'\t'<<db[i].reverse<<'\t'
                 <<h1[i]<<'\t'<<h2[i]<<'\t'<<both[i]<<'\n';
    return 0;
}
