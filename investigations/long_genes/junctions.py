# investigations/long_genes/junctions.py
"""Independent exon-junction endpoint for the adult intronic RNA comparison."""
import re
from collections import defaultdict
from introns import MOUSE,TAB,RNA,bam_list,read,write,hash_file,pd,np,pysam,AUTO

KEY=['chrom','start','end','code']
NAMES=KEY+['motif','db','unique','multi','overhang']


def annotation(genes):
    path=MOUSE/'gencode.vM10.annotation.gtf'
    h=read(RNA/'core_input_checksums.tsv')
    assert hash_file(path)==h.loc[h.input=='gencode_annotation','sha256'].item()
    ids=re.compile(r'(gene_id|transcript_id) "([^"]+)"')
    coordinates=defaultdict(list)
    with path.open('rt') as src:
        for line in src:
            if line.startswith('#'):continue
            data=line.rstrip().split('\t')
            if data[0] not in AUTO or data[2]!='exon':continue
            names=dict(ids.findall(data[8]))
            gene=names['gene_id']
            transcript=names['transcript_id']
            coordinates[(data[0],gene,transcript,data[6])].append((int(data[3])-1,int(data[4])))
    # Exact adjacent exon pairs. A gap seen in multiple gene annotations
    # is excluded even where both genes have the same transcription direction.
    parents=defaultdict(set)
    number=defaultdict(int)
    for (c,g,tx,strand),regions in coordinates.items():
        number[g]+=1
        for k,(a,b) in enumerate(sorted(regions)):
            if k:
                if a<prior:raise ValueError(('overlapping exons',tx,a,prior))
                if a>prior:
                    parents[(c,prior,a,{'+':1,'-':2}[strand])].add((g,tx))
            prior=b
    out=[]
    for k,assign in parents.items():
        ids={s[0] for s in assign}
        if len(ids)!=1:continue
        g,=ids
        if g not in genes and k[0]!='chr12':continue
        if g not in genes and k[1] not in (3873428,3891860):continue
        out.append([*k,g,number[g],len(assign)])
    a=pd.DataFrame(out,columns=KEY+['gene_id','ntx','observed_tx'])
    a['universal']=a.ntx.eq(a.observed_tx)
    assert a.observed_tx.between(1,a.ntx).all() and not a.duplicated(KEY).any()
    print('Annotation hash',hash_file(path),'genomic junctions',len(parents),'reviewed',len(a),flush=True)
    return a.sort_values(KEY).reset_index(drop=True)


def verify_direct(m,z):
    # For each adult sample check selected positive- and negative-strand
    # annotated gaps against the original aligned fragments by query name.
    out=[]
    for k,r in enumerate(m.itertuples()):
        with pysam.AlignmentFile(r.bam,'rb') as f:
            for code in [1,2]:
                test=z[(z.code==code)&(z[r.public_name]>0)]
                for j in test.sample(n=8,random_state=79453+k).itertuples():
                    names=set()
                    for a in f.fetch(j.chrom,j.start-1,j.start):
                        if a.is_unmapped or a.is_secondary or a.is_supplementary or a.is_qcfail:continue
                        if a.get_tag('NH')!=1:continue
                        p=a.reference_start
                        for op,size in a.cigartuples:
                            if op==3 and p==j.start and p+size==j.end:names.add(a.query_name)
                            if op in (0,2,3,7,8):p+=size
                    out.append([r.public_name,j.chrom,j.start,j.end,code,j.gene_id,getattr(j,r.public_name),len(names)])
    test=pd.DataFrame(out,columns=['sample',*KEY,'gene_id','star','bam'])
    write(test,TAB/'junction_checks.tsv')
    print('Independent checks',len(test),'agreement',test.star.eq(test.bam).sum(),flush=True)
    if not test.star.eq(test.bam).all():raise ValueError('Inspect STAR and BAM differences')


def run():
    m=bam_list()
    genes=read(TAB/'lab100_genes.tsv.gz',usecols=['main','gene_id','gid','name','chrom','strand'])
    target=genes[genes.main].copy()
    assert len(target)==1745 and target.gene_id.is_unique
    a=annotation(set(target.gene_id))
    key=pd.MultiIndex.from_frame(a[KEY])
    detail=[]
    proof=read(RNA/'dnmt3a_isoform_junctions_per_sample.tsv').set_index('sample')
    obs={}
    for r in m.itertuples():
        f=MOUSE/'aligned'/(r.public_name+'_SJ.out.tab')
        # First and last intronic bases in STAR are both one-based and included.
        z=read(f,header=None)
        assert z.shape[1]==9
        z.columns=NAMES
        assert z.code.isin([0,1,2]).all() and (z['unique']>=0).all()
        z['start']-=1
        assert z.start.ge(0).all() and z.start.lt(z.end).all() and not z.duplicated(KEY).any()
        d=z.set_index(KEY)['unique'].reindex(key)
        obs[r.public_name]=d.fillna(0).to_numpy('i8')
        for q,label in [(3873428,'long'),(3891860,'short')]:
            take=a.chrom.eq('chr12')&a.start.eq(q)&a.end.eq(3895542)
            assert take.sum()==1
            n=obs[r.public_name][take].item()
            assert n==proof.loc[r.public_name,label+'_diagnostic_STAR']
            assert n==proof.loc[r.public_name,label+'_diagnostic_BAM_fragments']
        rec=dict(sample=r.public_name,condition=r.condition,accession=r.accession,source=str(f),
                 sha256=hash_file(f),bytes=f.stat().st_size,reported=len(z),all_unique_observations=z.unique.sum(),
                 target_observations=d[a.gene_id.isin(target.gene_id).to_numpy()].sum())
        detail.append(rec)
        print(r.public_name,rec['reported'],rec['target_observations'],flush=True)
    b=pd.concat([a,pd.DataFrame(obs)],axis=1)
    b=b[b.gene_id.isin(target.gene_id)].copy()
    g=target.set_index('gene_id').loc[b.gene_id]
    assert np.array_equal(b.chrom,g.chrom)
    assert np.array_equal(b.code,np.where(g.strand=='+',1,2))
    verify_direct(m,b)
    write(pd.DataFrame(detail),TAB/'junction_sources.tsv')
    write(b,TAB/'junction_support.tsv.gz')
    matrices=[]
    for k,q in [('all',b),('universal',b[b.universal])]:
        totals=q.groupby('gene_id')[list(m.public_name)].sum()
        totals['n_junctions']=q.groupby('gene_id').size()
        totals=totals.reindex(target.gene_id,fill_value=0)
        assert (totals.to_numpy()>=0).all()
        matrices.append(totals.reset_index().assign(rule=k))
        print(k,len(totals),'with junctions',(totals.n_junctions>0).sum(),'with counts ≥10',
              (totals[m.public_name].mean(axis=1)>=10).sum())
    write(pd.concat(matrices,ignore_index=True),TAB/'junction_counts.tsv.gz')


if __name__=='__main__':run()
