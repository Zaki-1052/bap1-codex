# investigations/masking/headers.py
"""Determine the lab alignment reference from BAM command headers for relevant mouse experiments."""
from audit_reference import *
import shlex


def inputs():
    plans=[('fragments','H3K27ac_sources'),('fragments','ATAC_sources'),('polycomb','bam_sources'),('variant','bam_metadata')]
    for study,file in plans:
        for q in read(R/f'investigations/{study}/results/{file}.tsv').itertuples():
            label=q.assay if study=='fragments' else q.mark
            yield file,label,Path(q.bam)
    root=L/'workdir'
    for name in ['K119ubsamples_instance_peaksonly','K119ubsamples_instance_peaksonly_v3','K27acsamples_instance_peaksonly',
                 'K27me3samples_instance_peaksonly','260221_H3K36me2','260221_H3K36me3']:
        f=root/'DPA/samplesheets'/(name+'.csv')
        tab=pd.read_csv(f,encoding='utf-8-sig')
        for row in tab.itertuples():yield name,row.Factor,Path(row.bamReads)
    for f in (root/'aligned.aug10/sorted/P12').glob('index_*_early_*_H2AK119ub_*_aligned_reads.bam'):
        yield 'early_bams','P12_ub',f
    for f in (root/'aligned.aug10/sorted').glob('*_Bap1_Math1_*_GST-MeCP2_*_aligned_reads.bam'):
        if not f.name.startswith('._'):yield 'GST_BAM','GST',f


def inspect_bam(f):
    if not f.is_file():return dict(status='path_missing')
    with pysam.AlignmentFile(f,'rb') as b:
        pg=b.header.to_dict().get('PG',[])
        mapper=[p for p in pg if p.get('PN')=='bowtie2']
        if len(mapper)!=1:return dict(status='unresolved',n_mapper=len(mapper))
        r=mapper[0]
        cmd=shlex.split(r['CL'].strip('"'))
        path=cmd[cmd.index('-x')+1]
        fq=[cmd[cmd.index(k)+1] for k in ('-1','-2') if k in cmd]
        both=len(fq)==2 and all(Path(z).is_file() for z in fq)
        if b.has_index():mapped=b.mapped;unmapped=b.unmapped
        else:mapped=unmapped=None
        return dict(status='read',index=path,bowtie=r['VN'],has_fq_pair=both,paired=len(fq)==2,
                    mapped=mapped,unmapped=unmapped,contigs=b.nreferences,bytes=f.stat().st_size,
                    path_matches=path==str(LAB.with_suffix('')))


if __name__=='__main__':
    seen={}
    rows=[]
    for source,assay,path in inputs():
        if path not in seen:seen[path]=inspect_bam(path)
        rows.append(dict(source=source,assay=assay,bam=str(path),**seen[path]))
    m=pd.DataFrame(rows)
    write(m,TAB/'alignment_sources.tsv')
    print(m.groupby(['source','assay','status','index','has_fq_pair'],dropna=False).size())
    a=m.drop_duplicates('bam')
    print('distinct',len(a),'path recorded',a.status.eq('read').sum(),'matches',a.path_matches.eq(True).sum(),flush=True)
