# investigations/polycomb/code/gene_sets_masks.py
"""Which merged RefSeq intervals are missing from the reported H3K27me1 table?"""
from gene_sets import *
MASKS={'lab':L/'workdir/Func_annotation_v2/250123blacklist.bed',
       'encode_v2':L/'workdir/milo/joint_state/h2az-joint-states-pipeline/resources/mm10-blacklist.v2.bed.gz',
       'merged':M/'abc/reference/mm10_merged_blacklist.bed','cre_mask':M/'tads/cre_artifact_blacklist.bed','gap':GAPS}
LOCI=['Lsamp','Zbtb20','Rims1','Mctp1','Syt1','Reck','Plxnb1','Elovl2']
def main():
    x=read(TAB/'h3k27me1_intervals.tsv.gz')
    x['reported']=x.tested
    x['auto']=x.chrom.isin(AUTO)
    sources=[];records=[]
    for k,f in MASKS.items():
        b=bed(f)
        print(k,f,len(b),flush=True)
        assert b.start.lt(b.end).all()
        sources.append(dict(key=k,path=f,n=len(b),sha=hash_file(f)))
        x[k]=overlap_mask(x,b)
        x[k+'_left']=overlap_mask(x.assign(start=x.start-1),b)
    x['any_mask']=x.merged|x.cre_mask
    x['lab_or_encode']=x.lab|x.encode_v2
    x['any_plus_gap']=x.any_mask|x.gap
    x['width_group']=pd.cut(x.span,[0,10000,50000,100000,200000,500000,1000000,np.inf],right=False)
    x['width_group']=x.width_group.astype(str)
    for label,who in [('all',np.ones(len(x),bool)),('auto',x.auto),('auto_coding',x.auto&x.coding_member)]:
        u=x[who]
        for method in [*MASKS,*[k+'_left' for k in MASKS],'any_mask','lab_or_encode','any_plus_gap']:
            v=u[method]
            records.append(dict(scope=label,mask=method,unions=len(u),absent=(~u.reported).sum(),
                  mask_n=v.sum(),absent_mask=(~u.reported&v).sum(),absent_clean=(~u.reported&~v).sum(),
                  reported_mask=(u.reported&v).sum(),reported_clean=(u.reported&~v).sum()))
    print(pd.DataFrame(records).to_string(index=False),flush=True)
    write(pd.DataFrame(sources),TAB/'h3k27me1_masks.tsv')
    write(pd.DataFrame(records),TAB/'h3k27me1_mask_counts.tsv')
    a=x[x.auto&x.coding_member]
    z=a.groupby('width_group').agg(all_unions=('reported','size'),reported=('reported','sum'),
                       median_length=('span','median'),merged_mask=('merged','sum'),
                       encode_v2=('encode_v2','sum'),up=('up','sum'),down=('down','sum')).reset_index()
    print(z.sort_values('median_length').to_string(index=False),flush=True)
    write(z.sort_values('median_length'),TAB/'h3k27me1_length_groups.tsv')
    write(x.drop(columns=['tested','nr_only_test']),TAB/'h3k27me1_status.tsv.gz')
    g=read(OUT/'genes.tsv.gz').query('name in @LOCI').reset_index(drop=True)
    assert len(g)==len(LOCI)
    i,j=find_overlaps(g,x).T
    q=x.iloc[j].copy().reset_index(drop=True)
    q['symbol']=g.name.to_numpy()[i]
    q['M25_start']=g.start.to_numpy()[i]
    q['M25_end']=g.end.to_numpy()[i]
    overlap=np.minimum(q.M25_end,q.end)-np.maximum(q.M25_start,q.start)
    q['fraction_of_gene']=overlap/(q.M25_end-q.M25_start)
    q['fraction_of_interval']=overlap/q.span
    out=q[['symbol','M25_start','M25_end',*COLUMNS,'fraction_of_gene','fraction_of_interval','NM','NR',
           'reported','Fold','FDR','lab','merged','encode_v2','cre_mask','gap','members']]
    print(out.drop(columns='members').to_string(index=False),flush=True)
    write(out,TAB/'h3k27me1_examples.tsv')
if __name__=='__main__':main()
