# investigations/acquisition/annotation.py
"""Annotate all tested autosomal locations by known starts, islands, repeat classes and exons."""
from annotations_source import DOWN
from tiles import *
import re,gzip
import bioframe

GTF=M/'abc/reference/gencode.vM25.annotation.gtf.gz'
UC=read(TAB/'annotations.tsv').set_index('file')
RING=R/'investigations/ring_dna/results'


def get(name):
    p=DOWN/name
    assert hash_file(p)==UC.loc[name,'sha256']
    return p


def ucsc(key,columns):
    path=get(key+'.txt.gz')
    fields=re.findall('^  [`]([^`]+)[`] ',get(key+'.sql').read_text(),flags=re.M)
    assert set(columns)<=set(fields)
    v=read(path,header=None,names=fields,usecols=columns,keep_default_na=False)
    assert len(v)==UC.loc[path.name,'rows']
    return v


def gtf():
    print('GTF',GTF,hash_file(GTF),flush=True)
    rows=[];exons=[]
    with gzip.open(GTF,'rt') as f:
        for line in f:
            if line.startswith('#'):continue
            c,_,feature,s,t,_,strand,_,extra=line.rstrip().split('\t')
            if c not in AUTO:continue
            if feature=='exon':
                exons.append((c,int(s)-1,int(t)))
                continue
            if feature not in ['gene','transcript']:continue
            h=dict(re.findall(r'(\w+) "([^"]+)"',extra))
            rows.append((c,int(s)-1,int(t),strand,feature,h['gene_id'],h['gene_type'],h['gene_name'],h.get('transcript_id')))
    z=pd.DataFrame(rows,columns=[*COLUMNS,'strand','feature','gene_id','type','name','transcript_id'])
    assert z.strand.isin(['-','+']).all()
    z['tss']=np.where(z.strand.eq('+'),z.start,z.end-1)
    gene=z[z.feature.eq('gene')].copy()
    tx=z[z.feature.eq('transcript')].copy()
    assert gene.gene_id.is_unique and tx.transcript_id.is_unique
    joined=gene[gene.type.eq('protein_coding')].merge(read(OUT/'genes.tsv.gz'),on=[*COLUMNS,'strand','gene_id','tss'],validate='1:1')
    assert len(joined)==len(gene[gene.type.eq('protein_coding')])
    return gene,tx,pd.DataFrame(exons,columns=COLUMNS).drop_duplicates()


def point(g):
    return g[['chrom','tss']].assign(start=g.tss,end=g.tss+1)[COLUMNS]


def sources():
    gene,tx,exon=gtf()
    n=ucsc('ncbiRefSeq',['name','name2','chrom','strand','txStart','txEnd'])
    assert n.strand.isin(['+','-']).all()
    n=n[n.chrom.isin(AUTO)].copy()
    n['tss']=np.where(n.strand.eq('+'),n.txStart,n.txEnd-1)
    f=pd.read_parquet(KEEP/'cage.parquet',use_threads=False)
    assert len(f)==read(TAB/'cage_files.tsv').peaks.sum()
    e=[k for k in f if k.startswith('whole_E') and k.endswith('_above1')]
    y=[k for k in f if k.startswith('whole_N0') and k.endswith('_above1')]
    assert len(e)==8 and len(y)==4
    repeat=ucsc('rmsk',['genoName','genoStart','genoEnd','repClass']).rename(columns=dict(
          genoName='chrom',genoStart='start',genoEnd='end'))
    repeat=repeat[repeat.chrom.isin(AUTO)].copy()
    d={'gene_start':point(gene),'coding_start':point(gene[gene.type.eq('protein_coding')]),
       'transcript_start':point(tx),'refseq_start':point(n),'curated_start':point(n[n.name.str.startswith(('NM_','NR_'))]),
       'coding_body':gene.loc[gene.type.eq('protein_coding'),COLUMNS],'all_body':gene[COLUMNS],'exon':exon,
       'cage':f[COLUMNS],'cage_cerebellum':f.loc[f.positive,COLUMNS],
       'cage_embryo':f.loc[f[e].max(axis=1)>=2,COLUMNS],'cage_young':f.loc[f[y].max(axis=1)>=2,COLUMNS],
       'cage_late':f.loc[(f.whole_N30_max>=1)&(f.whole_adult_max>=1),COLUMNS],
       'repeats':repeat[COLUMNS]}
    for label in ['LINE','LTR','SINE','DNA','Simple_repeat','Satellite']:
        d[label]=repeat.loc[repeat.repClass.eq(label),COLUMNS]
    d['island_lab']=read(OUT/'islands.tsv.gz')[COLUMNS]
    for label,db in [('island','cpgIslandExt'),('island_unmasked','cpgIslandExtUnmasked')]:
        a=ucsc(db,['chrom','chromStart','chromEnd','length'])
        a=a[a.chrom.isin(AUTO)]
        assert (a.chromEnd-a.chromStart==a.length).all()
        d[label]=a.rename(columns={'chromStart':'start','chromEnd':'end'})[COLUMNS]
    for name,v in d.items():
        assert v.chrom.isin(AUTO).all() and v.start.ge(0).all() and (v.start<v.end).all()
        assert v.end.le(v.chrom.map(LENGTHS)).all()
        print(name,len(v),flush=True)
    tx.to_parquet(KEEP/'transcript.parquet',compression='zstd',index=False)
    gene.to_parquet(KEEP/'gene.parquet',compression='zstd',index=False)
    n.to_parquet(KEEP/'refseq.parquet',compression='zstd',index=False)
    return d


def query(z,p,a,b):
    """Distance from each center to the closest annotated base, plus overlap bp in each [a,b)."""
    if not len(z):return np.full(len(p),-1,dtype=int),np.zeros(len(p),int)
    # Merge overlapping and book-ended labels before computing the amount of sequence covered.
    idx=np.argsort(z.start.to_numpy())
    left=z.start.to_numpy()[idx]
    right=np.maximum.accumulate(z.end.to_numpy()[idx])
    separate=left[1:]>right[:-1]
    left=left[np.r_[True,separate]]
    right=right[np.r_[separate,True]]
    spans=np.r_[0,np.cumsum(right-left,dtype='i8')]
    def before(x):
        idx=right.searchsorted(x,side='right')
        return spans[idx]+np.maximum(0,x-left[np.minimum(idx,len(left)-1)])*(idx<len(left))
    covered=before(b)-before(a)
    assert (covered>=0).all() and (covered<=b-a).all()
    j=np.minimum(len(left)-1,right.searchsorted(p,side='right'))
    gap=np.where(p<left[j],np.minimum(left[j]-p,np.where(j>0,p-right[j-1]+1,2**30)),np.maximum(0,p-right[j]+1))
    assert (gap>=0).all()
    return gap.astype('i4'),covered.astype('i4')


def annotate(c,x,annotations):
    part={}
    tests=[]
    loc=x.center.to_numpy()
    a=x.start.to_numpy();b=x.end.to_numpy()
    assert np.all((a<=loc)&(loc<b))
    # Direct and bioframe checks include arbitrary-order positions, intervals and nearest distances.
    rng=np.random.default_rng(3123+int(c[3:]))
    ix=rng.choice(len(x),size=47,replace=False)
    for name,regions in annotations.items():
        z=regions.get(c,pd.DataFrame(columns=COLUMNS))
        gap,cov=query(z,loc,a,b)
        part[name]=gap
        if name in ['repeats','LINE','LTR','SINE','DNA','Simple_repeat','Satellite','exon','all_body','coding_body','island','island_unmasked']:
            part[name+'_bp']=cov
        if len(z):
            m=overlaps(loc,loc+1,z.start,z.end)
            np.testing.assert_array_equal(m,gap==0)
            if name in ['cage','transcript_start','repeats','island','exon']:
                g=bioframe.coverage(x.iloc[ix][COLUMNS],z)
                assert np.array_equal(g.start,a[ix])
                np.testing.assert_array_equal(g.coverage,cov[ix])
            # Independently compare direct distances from center to every reference interval.
            i=ix[0]
            target=np.min(np.maximum(0,np.maximum(z.start-loc[i],loc[i]-z.end+1)))
            assert gap[i]==target
        tests.append(dict(chrom=c,name=name,n_reference=len(z),n_center=int((gap==0).sum()),n_overlap=int((cov>0).sum())))
    v=pd.DataFrame(part)
    within=['transcript_start','refseq_start','gene_start','cage']
    assert np.all(v[within]>=0)
    v['any_tss']=v[within].min(axis=1)
    assert (v.transcript_start<=v.gene_start).all()
    return pd.concat([x.reset_index(drop=True),v],axis=1),tests


def main():
    src=sources()
    by={k:{c:z for c,z in v.groupby('chrom')} for k,v in src.items()}
    summits=read(RING/'anchors.tsv.gz')
    allsummits=[];records=[]
    for c in AUTO:
        t=monotonic()
        q=load(c,['chrom','start','end','clean','n']).query('clean and n>=5')[COLUMNS].copy()
        q['center']=q.start+N//2
        q['index']=-1
        sel=summits[summits.chrom==c]
        p=sel[['chrom','center']].assign(start=sel.center-250,end=sel.center+250,index=sel.index)
        assert not p.empty and (p.start>0).all()
        z,tests=annotate(c,pd.concat([q,p],ignore_index=True),by)
        dest=KEEP/'tiles'/(c+'_annotations.parquet')
        t1=z.iloc[:len(q)].drop(columns=['index'])
        t1.to_parquet(dest,compression='zstd',index=False)
        allsummits.append(z.iloc[len(q):])
        records.extend([dict(**r,sha256=hash_file(dest) if j==0 else '') for j,r in enumerate(tests)])
        print(c,len(q),len(p),round(monotonic()-t,1),flush=True)
    s=pd.concat(allsummits).sort_values('index').reset_index(drop=True)
    np.testing.assert_array_equal(s['index'],summits.index)
    np.testing.assert_array_equal(s.chrom,summits.chrom)
    np.testing.assert_array_equal(s.center,summits.center)
    np.testing.assert_array_equal(s.gene_start,summits.tss_dist)
    np.testing.assert_array_equal(s.coding_start,summits.tss_dist_coding)
    s.to_parquet(TAB/'summit_context.parquet',compression='zstd',index=False)
    write(pd.DataFrame(records),TAB/'annotation_qc.tsv')


if __name__=='__main__':main()
