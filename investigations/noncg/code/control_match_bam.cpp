// investigations/noncg/code/control_match_bam.cpp
// Reuse exact-matching logic for paired, read-name-adjacent BAMs from lab ATAC.
#define main fastq_main
#include "control_match.cpp"
#undef main
#include <htslib/sam.h>
static string bases(const bam1_t* b){
    const uint8_t* coded=bam_get_seq(b);
    string s(b->core.l_qseq,'N');
    for (int i=0;i<b->core.l_qseq;i++) s[i]=seq_nt16_str[bam_seqi(coded,i)];
    return s;
}
int main(int argc,char** argv){
    if(argc!=5)throw runtime_error("Usage: controls.fa output_prefix bam scratch_hits.tsv");
    make_index(argv[1]);
    string out(argv[2]);
    Scanner sc;
    uint64_t pairs=0,hits1=0,hits2=0,both=0,any=0;
    samFile *in=sam_open(argv[3],"r");
    if(!in)throw runtime_error("missing input");
    sam_hdr_t *header=sam_hdr_read(in);
    if(!header)throw runtime_error("missing header");
    bam1_t *a=bam_init1(),*b=bam_init1();
    ofstream saved(argv[4]),mates(out+".mates.tsv");
    mates<<"pair_num\tR1_hits\tR2_hits\tR1_chr\tR1_start\tR1_mapq\tR2_chr\tR2_start\tR2_mapq\n";
    int read_status;
    while((read_status=sam_read1(in,header,a))>=0){
        if(sam_read1(in,header,b)<0||strcmp(bam_get_qname(a),bam_get_qname(b))!=0)
            throw runtime_error("bad mate order or interrupted BAM");
        if(!(a->core.flag&BAM_FREAD1))swap(a,b);
        if(!(a->core.flag&BAM_FREAD1)||!(b->core.flag&BAM_FREAD2))throw runtime_error("bad flags");
        pairs++;
        auto sa=bases(a),sb=bases(b);
        // BAM sequences carry no terminal newline. Reset before each read.
        sc.word=0;sc.n_valid=0;
        auto ha=sc.scan(sa.c_str());
        sc.word=0;sc.n_valid=0;
        auto hb=sc.scan(sb.c_str());
        if(ha||hb){
            hits1+=(ha>0);hits2+=(hb>0);both+=(ha>0&&hb>0);any++;
            saved<<pairs<<'\t'<<ha<<'\t'<<hb<<'\t'<<sa<<'\t'<<sb<<'\n';
            mates<<pairs<<'\t'<<ha<<'\t'<<hb;
            for(auto b1:{a,b}){
                if(b1->core.flag&BAM_FUNMAP) mates<<"\t*\t-1\t0";
                else mates<<'\t'<<sam_hdr_tid2name(header,b1->core.tid)<<'\t'<<b1->core.pos<<'\t'<<(int)b1->core.qual;
            }
            mates<<'\n';
        }
    }
    if(read_status!=-1||!saved.good()||!mates.good())throw runtime_error("BAM read or output error");
    bam_destroy1(a);bam_destroy1(b);sam_hdr_destroy(header);
    if(sam_close(in)!=0)throw runtime_error("BAM close error");
    ofstream summary(out+".summary.tsv"),matches(out+".matches.tsv");
    summary<<"pairs\tvalid_words\tR1\tR2\tboth\tany\n"<<pairs<<'\t'<<sc.tot_words<<'\t'<<hits1<<'\t'<<hits2<<'\t'<<both<<'\t'<<any<<'\n';
    matches<<"start\tn_word_matches\n";
    for(size_t i=0;i<depth.size();i++) matches<<i<<'\t'<<depth[i]<<'\n';
    cout<<out<<" pairs "<<pairs<<" matches "<<any<<endl;
    return 0;
}
