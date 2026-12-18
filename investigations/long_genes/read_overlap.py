# investigations/long_genes/read_overlap.py
"""Identify why a requirement of 100% overlap on a read pair excludes so many intronic fragments."""
from introns import *
from collections import defaultdict
from intron_check import read_fragments

TYPES=('Rims1','Dnmt1','Tet1','Lsamp')
def main():
    local=TEMP/'overlap_check'
    local.mkdir(exist_ok=True)
    src=bam_list().query('public_name=="RNAseqLateCtrl2"').bam.item()
    d=read(RNA/'gencode_vM10_genes_bed_coordinates.tsv')
    genes=d[d.gene_symbol.isin(TYPES)].rename(columns={ACCESS:'gid'})
    assert len(genes)==len(TYPES)
    saf=read(TAB/'intron.saf.gz')
    saf['gid']=saf.GeneID.str.split('_').str[0]
    selected=saf.loc[saf.gid.isin(genes.gid)].drop(columns='gid')
    write(selected,local/'selected.saf')
    regions=saf[saf.gid.isin(genes.gid)].copy()
    records=[]
    with pysam.AlignmentFile(src,'rb') as bam,pysam.AlignmentFile(local/'selected.bam','wb',template=bam) as out:
        for gene in genes.sort_values(['chrom','start']).itertuples():
            f=regions[regions.gid==gene.gid].sort_values('Start')
            starts=f.Start.to_numpy(int)-1
            ends=f.End.to_numpy(int)
            tids=f.GeneID.to_numpy()
            collect=defaultdict(list)
            for r in bam.fetch(gene.chrom,gene.start,gene.end):
                if (r.is_unmapped or r.mate_is_unmapped or r.is_secondary or r.is_supplementary or
                    r.get_tag('NH')!=1 or any(k==3 for k,n in r.cigartuples)):continue
                if r.is_reverse==r.is_read1 and gene.strand=='-':continue
                if r.is_reverse!=r.is_read1 and gene.strand=='+':continue
                ids=set()
                for start,end in r.get_blocks():
                    i=starts.searchsorted(start,side='right')-1
                    ids.add(tids[i] if i>=0 and ends[i]>=end else 'invalid')
                if len(ids)==1 and 'invalid' not in ids:
                    collect[r.query_name].append((r,next(iter(ids))))
            for key,items in collect.items():
                if len(items)!=2 or items[0][1]!=items[1][1]:continue
                (a,label),(b,_)=items
                assert a.is_read1!=b.is_read1
                if max(a.mapping_quality,b.mapping_quality)<30:continue
                assert a.reference_start<=b.reference_start
                out.write(a)
                out.write(b)
                overlap=max(0,min(a.reference_end,b.reference_end)-b.reference_start)
                ops=[k for read in [a,b] for k,n in read.cigartuples]
                records.append([key,label,gene.gene_symbol,overlap>0,4 in ops,1 in ops,2 in ops])
    x=pd.DataFrame(records,columns=['key','label','name','overlaps','clipped','insertion','deletion'])
    assert x.key.is_unique
    result=local/'counts.tsv'
    prefix=os.getenv('CLEAVE_PREFIX','/home/ubuntu/miniconda3/envs/cleave')
    cmd=[os.getenv('CONDA_EXE','/home/ubuntu/miniconda3/bin/conda'),'run','--prefix',prefix,'--no-capture-output',
         'featureCounts','-p','--countReadPairs','-B','-Q','30','-s','2','--nonSplitOnly','--fracOverlap','1',
         '-F','SAF','-a',str(local/'selected.saf'),'--tmpDir',str(local),'-T','1','-o',str(result),
         '-R','CORE','--Rpath',str(local),str(local/'selected.bam')]
    print(shlex.join(cmd),flush=True)
    subprocess.run(cmd,cwd=local,check=True)
    y=read(local/'selected.bam.featureCounts',header=None,names=['key','reason','count','assigned_to'])
    assert len(x)==len(y)
    merged=x.merge(y,on='key',validate='one_to_one')
    assert len(merged)==len(x)
    assigned=merged[merged.reason.eq('Assigned')]
    assert assigned.label.eq(assigned.assigned_to).all()
    s=merged.groupby(['overlaps','clipped','insertion','deletion','reason']).size().reset_index(name='n')
    write(s,TAB/'intron_full_overlap_filter.tsv')
    print(s.to_string(index=False))
    audit=merged.groupby('name').size().to_frame('total')
    audit['assigned']=assigned.groupby('name').size()
    print(audit,flush=True)
if __name__=='__main__':main()
