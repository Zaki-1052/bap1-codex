# reviews/histone_overlap/controls.py
"""Check reuse of named H2AK119ub controls in developmental and genotype comparisons."""
from fixed import *
import pysam,json
import pyarrow.parquet as pq
import pyarrow as pa
pa.set_cpu_count(1);pa.set_io_thread_count(1)
WORK=Path(os.environ['WORK'])
INV=Path(os.environ['RESEARCH'])/'investigations'
segs=[1,5,12,19]
left,right=10000000,15000000

def encode(ch,start,width,fwd):
    return (np.int64(ch)*1_000_000_000+start)*131072+width*2+fwd
def from_bam(path):
    v=[];headers=set()
    with pysam.AlignmentFile(path,'rb',threads=1) as b:
        assert b.has_index()
        for c in segs:
            for i in b.fetch('chr'+str(c),left,right):
                if i.is_unmapped or i.is_secondary or i.is_supplementary or not i.is_read1 or not i.is_proper_pair or i.mapping_quality<30:continue
                pos=min(i.reference_start,i.next_reference_start)
                if pos<left or pos>=right or not 0<abs(i.template_length)<=65535:continue
                headers.add(':'.join(i.query_name.split(':')[:3]) if ':' in i.query_name else i.query_name.split('.')[0])
                v.append(encode(c,pos,abs(i.template_length),int(not i.is_reverse)))
    a=np.unique(v)
    assert len(a)>1000
    return a,','.join(sorted(headers))

def from_public(path):
    q=pq.read_table(source(path),use_threads=False,filters=[('ch','in',segs),('left','>=',left),('left','<',right),('mapq','>=',30)]).to_pandas(use_threads=False)
    return np.unique(encode(q.ch.astype('int64'),q.left.astype('int64'),q.span.astype('int64'),q.fwd_r1.astype('int64')))

def compare(a,b,tag):
    idx=np.searchsorted(a,b)
    shared=int((a[np.minimum(idx,len(a)-1)]==b).sum())
    # Orientation may be represented differently across old and new pipelines.
    shorter=np.intersect1d(a//2,b//2)
    return dict(comparison=tag,n_dev=len(a),n_geno=len(b),exact=shared,overlap_smaller=shared/min(len(a),len(b)),
                ignoring_orientation=len(shorter),fraction_unoriented=len(shorter)/min(len(np.unique(a//2)),len(np.unique(b//2))))
def check_counts(key,md):
    # Recover the group means directly on full-peak rows, and verify genotype vs age direction.
    f=only(inputs[key].parent,'*normalized_counts.csv')
    counts=pd.read_csv(source(f),index_col=0).rename(columns={'seqnames':'chrom'})
    complete=pd.read_table(source(inputs[key])).rename(columns={'Peak_Chr':'chrom','Peak_Start':'start','Peak_End':'end'})
    x=complete[POS+['Fold','FDR']+[i for i in complete if i.startswith('Conc_')]].merge(counts,on=POS,validate='1:1')
    assert len(x)==len(complete)
    for category in md.Condition.unique():
        columns=md.loc[md.Condition==category,'SampleID'].tolist()
        mean=x[columns].mean(axis=1)
        print(key,category,"group means below one",int((mean<1).sum()))
        err=np.log2(mean.clip(lower=1))-x['Conc_'+category]
        print(key,category,len(x),columns,'largest log-mean error',max(abs(err)))
        assert np.max(np.abs(err))<1e-6
def main(out):
    out.mkdir(exist_ok=False)
    print(sys.version,pd.__version__,pa.__version__,pysam.__version__)
    print('chromosomes',segs,'half-open left endpoint range',left,right,'MAPQ >=30')
    files_by_age={'Dev':'H2AK119ub_ctrl_dev.csv','GenoEarly':'P12_K119ubsamples_instance.csv','GenoLate':'K119ubsamples_instance.csv'}
    fragments={};category={};library=[];pairs=[]
    metadata=pd.read_table(source(INV/'fragments/results/public_metadata.tsv'))
    identity=pd.read_table(source(INV/'masking/results/read_identity.tsv'))
    for name,filename in files_by_age.items():
        md=pd.read_csv(source(DPA/'samplesheets'/filename))
        if name!='GenoLate':check_counts(name,md)
        for r in md[md.Condition.ne('mut')].itertuples():
            label=r.SampleID
            subgroup=name if name!='Dev' else name+'_'+r.Condition
            path=Path(r.bamReads)
            pair='';status='BAM';batch=''
            if name!='GenoLate':
                data,batch=from_bam(path)
                if name=='GenoEarly':pair=batch
                location=path
            else:
                # Match the genotype sample sheet to the public collection on date and control status.
                date=pd.to_datetime(path.name.split('_')[0].split('-')[0],format='%y%m%d').strftime('%Y-%m-%d')
                same=metadata[(metadata.public_name.str.startswith('H2AK119ubLateCtrl'))&metadata.collection_date.eq(date)]
                if len(same)>1:
                    # Within a date use the complete public group. Individual order is unnecessary for an all-pairs comparison.
                    used={v['public_run'] for v in library}
                    same=same[~same.run_accession.isin(used)].sort_values('public_name').head(1)
                assert len(same)==1
                pair=same.run_accession.item()
                status='public, same date group'
                location=WORK/'retained/fragments'/(pair+'.parquet')
                data=from_public(location)
                receipt=json.loads(source(INV/'fragments/results'/(pair+'_complete.json')).read_text())
                assert receipt['sha256']==files[location][-1]
                matched=identity[(identity['sample']==pair)&identity.method.eq('q30')&identity.best]
                assert len(matched)==1 and matched.expected.item()
                print('adult public control',pair,date,matched.track.item(),matched.correlation.item())
                if (WORK/'retained/masking/fragments'/(pair+'.parquet')).exists():
                    full=from_public(WORK/'retained/masking/fragments'/(pair+'.parquet'))
                    pairs.append(dict(input1=pair,input2=pair,**compare(data,full,'same_public_other_reference')))
            fragments[label]=data
            category[label]=subgroup
            library.append(dict(sample_sheet=label,group=subgroup,recorded_path=path,available=path.exists(),
                                source=location,bytes=location.stat().st_size,batch_header=batch,public_run=pair,evidence=status,
                                n_unique=len(data)))
    assert len(fragments)==18 and len(set(i['public_run'] for i in library if i['public_run']))==10
    for a,b in itertools.product(fragments,repeat=2):
        if category[a].startswith('Dev') and category[b].startswith('Geno'):
            pairs.append(dict(input1=a,input2=b,**compare(fragments[a],fragments[b],category[a]+'_vs_'+category[b])))
    z=pd.DataFrame(pairs)
    print(z.groupby('comparison').overlap_smaller.agg(['min','max','size']))
    print(z.groupby('comparison').fraction_unoriented.agg(['min','max','size']))
    z.to_csv(out/'identity.tsv',sep='\t',index=False)
    pd.DataFrame(library).to_csv(out/'libraries.tsv',sep='\t',index=False)
    manifest(out/'inputs.tsv')
    print('PASS')
if __name__=='__main__':main(Path(sys.argv[1]))
