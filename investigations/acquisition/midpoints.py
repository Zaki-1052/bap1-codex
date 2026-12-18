# investigations/acquisition/midpoints.py
"""Make 250 bp counts once, to evaluate 500 bp tiles with disjoint local flanks."""
from tiles import *
from argparse import ArgumentParser
import json
import pyarrow as pa
import pyarrow.parquet as pq

FOLDERS=R/'investigations'
LIBDIR=FOLDERS/'valleys/results'
DEST=KEEP/'reads'
STEP=250
QC=['proper','q30','unique','short','nucleosomal','long']
LABELS={'H3K4me3_late':'k4','H3K27ac_late':'ac','H3K27ac_early':'ac12','ATAC_late':'atac',
        'H3K27me3_late':'k27','H3K27me3_early':'k27_12','H3K27me1_late':'me1','H2AK119ub_late':'ub'}
pa.set_cpu_count(1)
pa.set_io_thread_count(1)


def metadata(key):
    x=read(LIBDIR/f'fragments_{key}.tsv')
    x['mark']=x.assay.map(LABELS)
    assert x.mark.notna().all()
    if key=='base':
        r=read(FOLDERS/'ring_dna/results/ring_fragments.tsv')
        r['mark']=np.where(r.role.eq('primary'),'ring','ring_extra')
        r['collection']=r.role
        r['gt']=r.condition
        r['stage']='adult'
        r['name']=r['sample']
        r['assembly']='lab'
        r['file']=[str(W/'retained/polycomb/bam_fragments'/f'{s}.parquet') for s in r['sample']]
        x=pd.concat([x,r],ignore_index=True)
        assert len(x)==61
    x=x[['sample','name','mark','stage','collection','gt','age','sex','assembly','file','source',*QC]].copy()
    x['set']=key
    if key.startswith('full'):x['mark']='full_'+x.mark
    assert x['sample'].is_unique and x['gt'].isin(['mut','ctrl']).all()
    assert np.all(x['unique']==x.short+x.nucleosomal+x.long)
    x['included']=~x['sample'].eq('SRR37101533')
    balanced=x[x.included].groupby(['mark','collection','gt']).size().unstack(fill_value=0)
    assert np.array_equal(balanced.ctrl,balanced.mut)
    x['order']=x.mark.map({'k4':1,'ring':2,'ring_extra':3,'atac':4}).fillna(5)
    return x.sort_values(['order','mark','sample']).drop(columns='order').reset_index(drop=True)


def one_chromosome(z,c):
    # Sorted by left, length, alignment quality. Ignore strand when collapsing duplicates.
    x=z.left.to_numpy(dtype=np.int64)
    y=z.span.to_numpy(dtype=np.int64)
    quality=z.mapq.to_numpy()
    assert len(x) and x.min()>=0 and (x+y).max()<=LENGTHS[c] and y.min()>=1
    same=(x[1:]==x[:-1])&(y[1:]==y[:-1])
    assert np.all(x[1:]>=x[:-1]) and np.all(quality[1:][same]>=quality[:-1][same])
    assert np.all((x[1:]!=x[:-1])|(y[1:]>=y[:-1]))
    pos=x+(y-1)//2
    high=quality>=30
    unique=high&np.r_[~same,True]
    where=[np.ones(len(x),bool),high,unique,unique&(y<100),unique&(y>=100)&(y<180),unique&(y>=180)]
    b=(LENGTHS[c]+STEP-1)//STEP
    counts={k:np.bincount(pos[ok]//STEP,minlength=b).astype('i4') for k,ok in zip(QC,where)}
    assert np.array_equal(counts['unique'],counts['short']+counts['nucleosomal']+counts['long'])
    # A direct check on an occupied bin per chromosome and all three coarser spans.
    i=(pos[len(pos)//2]//N)*2
    assert i>=7 and i+9<=b
    dx=pos-i*STEP
    for k,ok in zip(QC,where):
        for a,d in [(0,2),(-1,3),(-7,9)]:
            assert counts[k][i+a:i+d].sum()==np.sum((dx>=a*STEP)&(dx<d*STEP)&ok)
    return counts


def save(r):
    src=Path(r.file)
    # Permit relocation of files created under the private root.
    if src.is_relative_to('/data2/codex/work'):
        src=W/src.relative_to('/data2/codex/work')
    assert src.is_relative_to(W) and hash_file(src)==r.source
    output=DEST/f'{r.sample}_{r.assembly}.parquet'
    checked=output.with_suffix('.json')
    code=hash_file(Path(__file__))
    if checked.exists():
        record=json.loads(checked.read_text())
        assert record['script']==code and record['input']==r.source and record['sha256']==hash_file(output)
        return record
    df=pd.read_parquet(src,columns=['ch','left','span','mapq'],use_threads=False)
    assert len(df)==r.proper and df.ch.between(1,19).all() and (df.mapq>=30).sum()==r.q30
    assert df.ch.is_monotonic_increasing
    start=np.searchsorted(df.ch,np.arange(1,21))
    sums={k:0 for k in QC}
    schema=pa.schema([(name,pa.int32()) for name in QC])
    with pq.ParquetWriter(output,schema,compression='zstd') as writer:
        for j,c in enumerate(AUTO):
            x=one_chromosome(df.iloc[start[j]:start[j+1]],c)
            table=pa.table(x,schema=schema)
            assert table.num_rows<=2**20
            writer.write_table(table,row_group_size=table.num_rows)
            for k in QC:sums[k]+=int(x[k].sum())
    for key in QC:assert sums[key]==getattr(r,key),(r.sample,key,sums[key],getattr(r,key))
    m=pq.ParquetFile(output)
    assert m.num_row_groups==19
    for j,c in enumerate(AUTO):
        assert m.metadata.row_group(j).num_rows==(LENGTHS[c]+STEP-1)//STEP
    record=dict(script=code,input=r.source,filename=output.name,sha256=hash_file(output),bytes=output.stat().st_size,
                row_groups=m.num_row_groups,width=STEP)
    before=checked.with_suffix('.new')
    before.write_text(json.dumps(record,indent=2))
    before.replace(checked)
    return record


def run(key):
    meta=metadata(key)
    print(meta.groupby(['mark','gt']).size(),flush=True)
    rows=[]
    for r in meta.itertuples():
        t=monotonic()
        rec=save(r)
        rows.append(rec)
        print(r.name,rec['sha256'],rec['bytes'],round(monotonic()-t,1),flush=True)
    write(pd.concat([meta,pd.DataFrame(rows)],axis=1),TAB/f'counts_{key}.tsv')


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('set',choices=['base','me1','ub','full_ac','full_ub'])
    run(p.parse_args().set)
