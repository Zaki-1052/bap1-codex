// investigations/cell_identity/aggregate.cpp
// Stream 1-based sorted Matrix Market integers. Each nucleus belongs to
// exactly one author-defined class / region / donor combination.
#include <cstdio>
#include <cassert>
#include <fstream>
#include <vector>
#include <cstring>
#include <iostream>
#include <cstdint>
using namespace std;

int number(int first, int delimiter){
    int x = 0;
    assert(first>='0' && first<='9');
    while(first!=delimiter) {
        assert(first>='0' && first<='9' && x<100000000);
        x=x*10+first-'0';
        first=getchar_unlocked();
    }
    return x;
}
int main(int argc, char **argv){
    assert(argc==4);
    ifstream map(argv[1]);
    int id,ng=0;
    vector<int> group;
    while (map>>id){
        assert(id>=0);
        group.push_back(id);
        ng=max(id+1,ng);
    }
    char line[200];
    assert(fgets(line,200,stdin) && !strcmp(line,"%%MatrixMarket matrix coordinate integer general\n"));
    int n,m;
    long long nnz;
    assert(fgets(line,200,stdin) && sscanf(line,"%d %d %lld",&n,&m,&nnz)==3);
    assert(n==24409 && m==611034 && (int)group.size()==m && nnz==1026400102 && 0<ng && ng<5000);
    vector<int> total(m),genes(m);
    vector<uint32_t> umi(size_t(ng)*n),det(size_t(ng)*n);
    int pi=-1,pj=-1;
    for(long long k=0;k<nnz;k++){
        int i=number(getchar_unlocked(),' ')-1;
        int j=number(getchar_unlocked(),' ')-1;
        int v=number(getchar_unlocked(),'\n');
        assert(i>=0&&i<n&&j>=0&&j<m&&v>0);
        assert(j==pj+1 || (j==pj && i>pi));
        auto key=size_t(group[j])*n+i;
        assert(UINT32_MAX-umi[key] >= uint32_t(v));
        umi[key]+=v;
        ++det[key];
        total[j]+=v;
        ++genes[j];
        pi=i;pj=j;
    }
    assert(pj==m-1 && getchar_unlocked()==EOF && !ferror(stdin));
    cerr<<ng<<" groups, "<<nnz<<" entries, "<<n<<" genes, "<<m<<" cells\n";
    ofstream out(argv[2],ios::binary);
    for (auto& a: {&umi,&det})out.write((char*)a->data(),a->size()*4);
    out.close();
    assert(out.good());
    ofstream qc(argv[3]);
    for(int i=0;i<m;i++)qc<<total[i]<<'\t'<<genes[i]<<'\n';
    qc.close();
    assert(qc.good());
}
