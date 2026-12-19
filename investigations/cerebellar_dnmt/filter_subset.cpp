// investigations/cerebellar_dnmt/filter_subset.cpp
// Restricted check of the modified-CH filter on public paired reads. Store
// the requested seeds only, then scan the full reference in both directions.
// No read receives a location unless each mate has a unique converted seed.
#include <zlib.h>
#include <algorithm>
#include <array>
#include <cctype>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <vector>

using namespace std;
using U=uint64_t;
const int offset_seed=8, kmer=32, max_insert=1000, min_quality=20;
static inline void ensure(bool ok,const string& message) {
    if(!ok) throw runtime_error(message);
}
static inline char complement(char b) {
    switch(b) {case 'A':return 'T'; case 'C':return 'G'; case 'G':return 'C'; case 'T':return 'A'; default:return 'N';}
}
static inline int code(char b) {
    switch(b) {case 'A':return 1; case 'G':return 2; case 'C': case 'T':return 3; default:return 0;}
}
static U seed(const string& seq,bool mate2) {
    if(seq.size()<kmer+offset_seed) return 0;
    U key=0;
    for(int j=0;j<kmer;++j) {
        char b=mate2 ? complement(seq[offset_seed+kmer-1-j]) : seq[offset_seed+j];
        int base=code(b);
        if(!base)return 0;
        key=(key<<2)|base;
    }
    return key;
}
struct Read {
    string id,seq,quality;
    void orient() {
        reverse(seq.begin(),seq.end());
        reverse(quality.begin(),quality.end());
        for(auto& b:seq)b=complement(b);
    }
    int size() const {return int(seq.size());}
};
struct Fastq {
    gzFile file;
    explicit Fastq(const string& name):file(gzopen(name.c_str(),"rb")) {
        ensure(file,"cannot open "+name);
        gzbuffer(file,1<<20);
    }
    bool line(string& s) {
        char buf[1024];
        if(!gzgets(file,buf,sizeof(buf))) {
            ensure(gzeof(file),"FASTQ decompression error");
            return false;
        }
        s=buf;
        ensure(!s.empty()&&s.back()=='\n',"truncated FASTQ");
        s.pop_back();
        return true;
    }
    bool next(Read& read) {
        string sep;
        if(!line(read.id))return false;
        ensure(line(read.seq)&&line(sep)&&line(read.quality)&&read.id.at(0)=='@'&&sep.at(0)=='+'&&
               read.seq.size()==read.quality.size(),"bad FASTQ entry");
        read.id=read.id.substr(0,read.id.find(' '));
        return true;
    }
    ~Fastq(){gzclose(file);}
};

// A rolling 2-bit encoding has no collisions before hashing. Open addressing
// always compares full keys. The bit array avoids many large-table reads.
struct Seeds {
    static constexpr U width=1UL<<25, bits=1UL<<27;
    struct Item {U key,where;};
    vector<Item> table;
    vector<U> bloom;
    U filled=0;
    Seeds():table(width),bloom(bits/64){}
    static U mix(U a) {
        a^=a>>33; a*=0xff51afd7ed558ccdULL;
        a^=a>>33; a*=0xc4ceb9fe1a85ec53ULL; return a^(a>>33);
    }
    Item& lookup(U key,U h) {
        U i=h&(width-1);
        while(table[i].key && table[i].key!=key)i=(i+1)&(width-1);
        return table[i];
    }
    void add(U key) {
        if(!key)return;
        U h=mix(key),b=h>>(64-27);
        bloom[b>>6]|=1UL<<(b&63);
        Item& item=lookup(key,h);
        if(!item.key) {item.key=key; ++filled;}
        ensure(filled<width/2,"too many distinct seeds");
    }
    U locate(U key) {
        if(!key)return 0;
        return lookup(key,mix(key)).where;
    }
    void scan(const string& seq,size_t chr,bool rev) {
        U key=0;
        int known=0;
        U prefix=((chr+1)<<33)|(U(rev)<<32);
        for(size_t j=0;j<seq.size();++j) {
            int b=code(rev ? complement(seq[seq.size()-j-1]) : seq[j]);
            if(!b) {known=0;key=0;continue;}
            key=(key<<2)|b;
            if(++known<kmer)continue;
            U h=mix(key),bit=h>>(64-27);
            if((bloom[bit>>6]&(1UL<<(bit&63)))==0)continue;
            Item& item=lookup(key,h);
            // Zero denotes absence, one denotes multiple converted hits.
            if(item.key)item.where=item.where ? 1 : (prefix|(j+1-kmer));
        }
    }
};

struct Reference {
    vector<string> names,seq;
    explicit Reference(const string& file,Seeds& seeds) {
        ifstream index(file+".fai");
        string name,rest,line;
        int length;
        ifstream fasta(file);
        while(index>>name>>length) {
            getline(index,rest);
            ensure(bool(getline(fasta,line))&&line==">"+name,"FASTA name mismatch");
            string data;
            data.reserve(length);
            while(int(data.size())<length&&getline(fasta,line))data+=line;
            ensure(int(data.size())==length,"FASTA length mismatch");
            for(auto& base:data)base=toupper(base);
            seeds.scan(data,names.size(),false);
            seeds.scan(data,names.size(),true);
            cerr<<"scanned "<<name<<" "<<length<<endl;
            names.push_back(name);
            seq.emplace_back(move(data));
        }
        ensure(!names.empty()&&!getline(fasta,line),"missing contigs");
    }
};
struct Locus {
    const string& seq;
    bool rev;
    char base(int pos) const {
        return rev ? complement(seq[seq.size()-1-pos]) : seq[pos];
    }
    int plus_c(int pos) const {
        return rev ? int(seq.size())-pos-2 : pos;
    }
};
struct Hit {
    const Read& r;
    int start;
    int end() const {return start+r.size();}
    int errors(const Locus& locus) const {
        int errors=0;
        for(int j=0;j<r.size();++j) {
            char ref=locus.base(start+j),b=r.seq[j];
            if(!code(ref))return 5;
            if(b!=ref && !(ref=='C'&&b=='T'))++errors;
        }
        return errors;
    }
    // Ignore non-CH sites between successive reference CHs. Do not assume
    // a quality cutoff when flagging protected CH sites for exclusion.
    int longest_run(const Locus& locus) const {
        int best=0,run=0;
        for(int j=0;j<r.size();++j) {
            if(locus.base(start+j)!='C'||locus.base(start+j+1)=='G')continue;
            run=r.seq[j]=='C' ? run+1 : 0;
            best=max(run,best);
        }
        return best;
    }
};
struct CG {int pos,m;};
void analyze(const string& stem,Seeds& seeds,const Reference& ref,ostream& totals) {
    Fastq f(stem+"_1.fastq.gz"),g(stem+"_2.fastq.gz");
    Read a,b;
    gzFile out=gzopen((stem+"_cg.tsv.gz").c_str(),"wb2");
    ensure(out,"cannot open target");
    gzbuffer(out,1<<20);
    ensure(gzprintf(out,"chrom\tpos\tstrand\tm\tfilter\tfragment\n")>0,"header error");
    U pairs=0,bases=0,seeded=0,unique=0,consistent=0,aligned=0,distinct=0;
    array<U,4> fragments{},calls{},modified{},ch{},mch{};
    unordered_set<U> seen;
    vector<CG> sites;
    while(f.next(a)) {
        ensure(g.next(b)&&a.id==b.id,"unpaired read");
        ++pairs;
        bases+=a.size()+b.size();
        U s1=seed(a.seq,false),s2=seed(b.seq,true);
        if(!s1||!s2)continue;
        ++seeded;
        U p=seeds.locate(s1),q=seeds.locate(s2);
        if(p<=1||q<=1)continue;
        ++unique;
        if((p>>32)!=(q>>32))continue;
        int chr=int(p>>33)-1;
        Locus locus{ref.seq.at(chr),bool((p>>32)&1)};
        int start=int(uint32_t(p))-offset_seed;
        int end=int(uint32_t(q))+offset_seed+kmer;
        if(start<0||end>=int(locus.seq.size())||end-start<max(a.size(),b.size())||end-start>max_insert)continue;
        ++consistent;
        b.orient();
        Hit one{a,start},two{b,end-b.size()};
        if(one.errors(locus)>4||two.errors(locus)>4)continue;
        ++aligned;
        U fragment=((p>>32)<<42)|(U(start)<<10)|U(end-start);
        if(!seen.insert(fragment).second)continue;
        ++distinct;
        bool consecutive=max(one.longest_run(locus),two.longest_run(locus))>=3;
        int nch=0,unconverted=0;
        sites.clear();
        for(int pos=start;pos<end;++pos) {
            if(pos>=one.end()&&pos<two.start) {pos=two.start-1;continue;}
            if(locus.base(pos)!='C')continue;
            int qa=pos<one.end()?int(a.quality[pos-one.start])-33:-1;
            int qb=pos>=two.start?int(b.quality[pos-two.start])-33:-1;
            char base=qa>=qb?a.seq[pos-one.start]:b.seq[pos-two.start];
            if(base!='C'&&base!='T')continue;
            if(locus.base(pos+1)=='G') {
                if(max(qa,qb)>=min_quality)sites.push_back({locus.plus_c(pos),base=='C'});
            } else if(code(locus.base(pos+1))) {
                ++nch; unconverted+=base=='C';
            }
        }
        // 3 triggers all stress tests. 2 and 1 trigger successively broader
        // screens. A run on a lower quality overlapping mate still triggers 3.
        int flag=consecutive?3:unconverted>=3?2:unconverted>0?1:0;
        ++fragments[flag];
        ch[flag]+=nch;
        mch[flag]+=unconverted;
        for(auto cg:sites) {
            ++calls[flag]; modified[flag]+=cg.m;
            ensure(gzprintf(out,"%s\t%d\t%d\t%d\t%d\t%lu\n",ref.names[chr].c_str(),cg.pos,
                            int(locus.rev),cg.m,flag,pairs)>0,"write error");
        }
    }
    ensure(!g.next(b)&&gzclose(out)==Z_OK,"pair mismatch or output failure");
    string name=stem.substr(stem.find_last_of('/')+1);
    for(int k=0;k<4;++k) {
        totals<<name<<'\t'<<pairs<<'\t'<<bases<<'\t'<<seeded<<'\t'<<unique<<'\t'<<consistent<<'\t'
              <<aligned<<'\t'<<distinct<<'\t'<<k<<'\t'<<fragments[k]<<'\t'<<calls[k]<<'\t'<<modified[k]
              <<'\t'<<ch[k]<<'\t'<<mch[k]<<endl;
    }
    cerr<<"completed "<<name<<" "<<pairs<<" "<<distinct<<endl;
}
int main(int argc,char**argv) {
    ensure(argc>=4,"usage: filter_subset FASTA qc.tsv paired_stem ...");
    Seeds seeds;
    for(int k=3;k<argc;++k) {
        for(int j=1;j<=2;++j) {
            Fastq file(string(argv[k])+"_"+to_string(j)+".fastq.gz");
            Read r;
            while(file.next(r))seeds.add(seed(r.seq,j==2));
            cerr<<"unique queries "<<seeds.filled<<endl;
        }
    }
    Reference ref(argv[1],seeds);
    ofstream totals(argv[2]);
    totals<<"run\tpairs\tbases\tseeds\tunique_both\tconsistent\taligned\tdistinct\tfilter\tfragments\tcg\tmcg\tch\tmch"<<endl;
    for(int k=3;k<argc;++k)analyze(argv[k],seeds,ref,totals);
    ensure(totals.good(),"output error");
}
