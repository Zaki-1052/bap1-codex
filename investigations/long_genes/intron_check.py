# investigations/long_genes/intron_check.py
"""Independent pysam count of nonspliced RNA pairs wholly inside a single intron decile."""
from introns import *
from collections import defaultdict


def read_fragments(bam,region,starts,ends,idx):
    # For each read, reject any reference-aligned block outside one of the masked introns.
    records=defaultdict(list)
    for r in bam.fetch(region.chrom,region.start,region.end):
        if (r.is_unmapped or r.mate_is_unmapped or r.is_secondary or r.is_supplementary or
            r.get_tag('NH')!=1 or any(k==3 for k,n in r.cigartuples)):continue
        assert r.is_read1!=r.is_read2
        direction='+' if (r.is_reverse==r.is_read1) else '-'
        bins=set()
        for start,end in r.get_blocks():
            i=starts.searchsorted(start,side='right')-1
            if i<0 or ends[i]<end:
                bins.add(-1)
                break
            bins.add(idx[i])
        if len(bins)==1 and -1 not in bins:
            records[r.query_name].append((r.is_read1,r.mapping_quality,direction,next(iter(bins))))
    counts=np.zeros((10,2),int)
    for k,items in records.items():
        if len(items)<2:continue
        assert len(items)==2 and items[0][0]!=items[1][0]
        if max(r[1] for r in items)<30:continue
        if items[0][2:]!=items[1][2:]:continue
        sense=(items[0][2]==region.strand)
        counts[items[0][3],int(not sense)]+=1
    return counts


def main():
    a=read(TAB/'intron.saf.gz')
    a['gid']=a.GeneID.str.split('_').str[0]
    a['decile']=a.GeneID.str.split('_').str[1].astype(int)
    d=read(RNA/'gencode_vM10_genes_bed_coordinates.tsv')
    d=d[d[ACCESS].isin(a.gid)].rename(columns={ACCESS:'gid'})
    names=['Dnmt1','Tet1','Tet2','Tet3','Syt1','Rims1','Mctp1','Zbtb20','Lsamp','Tiam1','Rbfox3']
    # Add a reproducible set spanning both strands and degrees of fragmentation.
    chosen=pd.concat([d[d.gene_symbol.isin(names)],d[d.strand.eq('+')].sample(10,random_state=198),
                      d[d.strand.eq('-')].sample(10,random_state=423)]).drop_duplicates('gid')
    official=[read(TAB/f'intron_{key}.tsv.gz').set_index(['gid','decile']) for key in ['sense','opposite']]
    assert official[0].index.equals(official[1].index)
    out=[]
    files=bam_list()
    for item in files.loc[files.public_name.str.endswith(('2','6'))].itertuples():
        with pysam.AlignmentFile(item.bam,'rb') as bam:
            for gene in chosen.itertuples():
                f=a.loc[a.gid.eq(gene.gid)].sort_values('Start')
                counts=read_fragments(bam,gene,f.Start.to_numpy()-1,f.End.to_numpy(),f.decile.to_numpy())
                for j,table in enumerate(official):
                    target=table.loc[gene.gid,item.public_name].reindex(range(10),fill_value=0).to_numpy()
                    for i in range(10):
                        out.append([gene.gid,gene.gene_symbol,gene.strand,item.public_name,['sense','opposite'][j],
                                    i,counts[i,j],target[i]])
        print(item.public_name,len(out),flush=True)
    q=pd.DataFrame(out,columns=['gid','symbol','strand','sample','direction','decile','direct','featureCounts'])
    q['difference']=q.direct-q.featureCounts
    # The strict featureCounts filter counts a subset. The subsequent
    # HTSlib stage must match the direct tally in every gene and decile.
    if len(q)==0 or q.direct.sum()<=0 or q.featureCounts.sum()<=0:
        raise ValueError('Missing one or both sets of counts')
    if not q.difference.ge(0).all():raise ValueError('Unexpected featureCounts excess')
    path=TAB/'intron_check.tsv.gz'
    if path.is_file():pd.testing.assert_frame_equal(q,read(path))
    else:write(q,path)
    print(q.groupby(['direction','strand'])[['direct','featureCounts']].sum())
    print(q.difference.value_counts().head(15))
    print(q.loc[q.difference.ne(0)].head(10).to_string(index=False))
    print('direct',q.direct.sum(),'strict featureCounts',q.featureCounts.sum(),
          'nonidentical rows',q.difference.ne(0).sum(),flush=True)


if __name__=='__main__':main()
