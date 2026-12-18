// investigations/noncg/code/read_fragments.cpp
// Read only the original laboratory alignments, emit a fixed-size internal record
// for one positive TLEN mate of each primary, proper autosomal paired fragment.
#include <htslib/sam.h>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <map>
#include <string>
#include <stdexcept>
#include <vector>
using namespace std;
struct Frag {int32_t start;int32_t span;int16_t chr;uint8_t quality;uint8_t flags;};
static_assert(sizeof(Frag)==12,"Unexpected record layout");
int main(int argc,char** argv){
  if(argc!=3)throw runtime_error("Arguments are input.bam output.bin");
  samFile* in=sam_open(argv[1],"r");
  if(!in)throw runtime_error("Could not open input");
  sam_hdr_t* hdr=sam_hdr_read(in);
  if(!hdr)throw runtime_error("Missing BAM header");
  FILE* output=fopen(argv[2],"wb");
  if(!output)throw runtime_error("Missing output");
  vector<int> chrom(sam_hdr_nref(hdr));
  for(int i=1;i<=19;i++){
    int id=sam_hdr_name2tid(hdr,("chr"+to_string(i)).c_str());
    if(id<0)throw runtime_error("Missing autosome");
    chrom[id]=i;
  }
  auto* b=bam_init1();
  int status;
  uint64_t all=0,proper=0,positive=0,negative=0,zero=0,inverted=0,secondary=0,n1=0,n2=0;
  while((status=sam_read1(in,hdr,b))>=0){
    ++all;auto& z=b->core;
    if(z.flag&(BAM_FSECONDARY|BAM_FSUPPLEMENTARY)){secondary++;continue;}
    if(z.tid<0||!chrom[z.tid])continue;
    if(!(z.flag&BAM_FPAIRED)||!(z.flag&BAM_FPROPER_PAIR)||z.flag&(BAM_FUNMAP|BAM_FMUNMAP)||z.mtid!=z.tid)continue;
    ++proper;
    if(z.flag&BAM_FREAD1)++n1;
    if(z.flag&BAM_FREAD2)++n2;
    if(!z.isize){zero++;continue;}
    if(z.isize<0){negative++;continue;}
    ++positive;
    if(z.pos>z.mpos)++inverted;
    auto start=min(z.pos,z.mpos);
    if(start<0||z.isize>1000000||start+z.isize>sam_hdr_tid2len(hdr,z.tid))throw runtime_error("Unexpected template span");
    Frag f{int32_t(start),int32_t(z.isize),int16_t(chrom[z.tid]),uint8_t(z.qual),uint8_t((z.flag&BAM_FDUP)!=0)};
    if(fwrite(&f,sizeof(f),1,output)!=1)throw runtime_error("Output write failure");
  }
  if(status!=-1 || fclose(output))throw runtime_error("Truncated BAM or incomplete write");
  bam_destroy1(b);sam_hdr_destroy(hdr);
  if(sam_close(in)!=0)throw runtime_error("Input close failure");
  cout<<"all\tproper_autosomal\tpositive_tlen\tnegative_tlen\tzero_tlen\tinverted\tsecondary_supp\tn1\tn2\n";
  cout<<all<<'\t'<<proper<<'\t'<<positive<<'\t'<<negative<<'\t'<<zero<<'\t'<<inverted<<'\t'<<secondary<<'\t'<<n1<<'\t'<<n2<<endl;
  return 0;
}
