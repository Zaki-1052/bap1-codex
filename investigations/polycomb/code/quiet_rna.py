# investigations/polycomb/code/quiet_rna.py
"""Read the adult STAR alignments directly in quiet regions, counting any aligned base on either strand."""
from specificity import *
from zic_rna import PATH
from datetime import datetime,timezone
import pysam,json

def panel():
    d=read(TAB/'laas_both_regions.tsv.gz',low_memory=False)
    selected=['quiet','expressed_3','expressed_5','both','new_only','ring_only']
    keep=d[selected].any(axis=1)
    x=d.loc[keep,['chrom','start','end','landmark','part','n_read_max','both_upper_quartile',*selected]].copy()
    assert x[selected].sum(axis=1).eq(1).all() and (x.end-x.start==4000).all()
    x['key']=x.landmark+'_'+x.part
    assert x.key.is_unique
    x['group']=x[selected].idxmax(axis=1)
    return x.sort_values(['chrom','start','end']).reset_index(drop=True)

def count(bam,r):
    full=set(); primary=set(); unique=set(); high=set(); splice=set()
    for q in bam.fetch(r.chrom,r.start,r.end):
        if q.is_unmapped or q.is_qcfail:continue
        if not any(a<r.end and b>r.start for a,b in q.get_blocks()):continue
        full.add(q.query_name)
        if q.is_secondary or q.is_supplementary:continue
        primary.add(q.query_name)
        assert q.has_tag('NH')
        if q.get_tag('NH')!=1:continue
        unique.add(q.query_name)
        if q.mapping_quality>=30:high.add(q.query_name)
        if any(t==3 for t,_ in q.cigartuples):splice.add(q.query_name)
    return [len(z) for z in [full,primary,unique,high,splice]]

def main():
    meta=read(TAB/'zic_rna_libraries.tsv')
    x=panel()
    keys=hashlib.sha256('\n'.join(x.key).encode()).hexdigest()
    cols=['any','primary','unique','mapq30','spliced']
    out=[]
    for s in meta.itertuples():
        final=FOLDER/(s.sample+'_window.parquet')
        check=FOLDER/(s.sample+'_window.json')
        source=PATH/'aligned'/f'{s.sample}_Aligned.sortedByCoord.out.bam'
        print(datetime.now(timezone.utc).isoformat(),source,flush=True)
        if check.exists():
            a=json.loads(check.read_text())
            assert a['keys']==keys and a['bam_bytes']==source.stat().st_size and hash_file(final)==a['output']
            y=pd.read_parquet(final,use_threads=False)
        else:
            with pysam.AlignmentFile(source,'rb') as bam:
                data=[count(bam,r) for r in x.itertuples(index=False)]
            y=pd.DataFrame(data,columns=cols)
            y.to_parquet(final,index=False)
            check.write_text(json.dumps(dict(sample=s.sample,keys=keys,bam_bytes=source.stat().st_size,output=hash_file(final)),indent=2))
        assert len(y)==len(x) and (y.primary<=y['any']).all() and (y['unique']<=y.primary).all()
        out.append(pd.concat([x,y],axis=1).assign(sample=s.sample,gt=s.condition,sf=s.size_factor))
    d=pd.concat(out,ignore_index=True)
    write(d,TAB/'quiet_rna_counts.tsv.gz')
    z=d.groupby(['key','group','both_upper_quartile'])[cols].sum().reset_index()
    y=[]
    for k,a in list(z.groupby('group'))+[('both_upper_quartile',z[z.both_upper_quartile])]:
        for c in cols:
            y.append([k,c,len(a),a[c].eq(0).sum(),a[c].sum(),*a[c].quantile([.5,.9,1])])
    q=pd.DataFrame(y,columns=['group','filter','n','n_zero','total','median','p90','max'])
    write(q,TAB/'quiet_rna_summary.tsv')
    print(q[q['filter'].isin(['any','unique','spliced'])].to_string(index=False))
    d['normalized']=d['unique']/d.sf
    r=d.groupby(['key','group','gt']).normalized.mean().unstack().reset_index()
    r['change']=np.log2((r.mut+.5)/(r.ctrl+.5))
    write(r,TAB/'quiet_rna_by_site.tsv.gz')
    print(r.groupby('group')[['ctrl','mut','change']].median().round(3))
if __name__=='__main__':main()
