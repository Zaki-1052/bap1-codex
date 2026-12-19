# investigations/polycomb/code/bam_sources.py
"""Recover early H3K27me3 and adult Ring1B paired fragment counts from local, coordinate-sorted BAMs."""
from anchors import *
from checkpoint_me3 import DT,save
import json,pysam,shlex,subprocess,shutil
import pyarrow.parquet as pq
from datetime import datetime,timezone

BAM=L/'workdir/aligned.aug10/sorted'
OUTPUT=RET/'bam_fragments'
TEMP=SCRATCH/'bam'
for p in (OUTPUT,TEMP):p.mkdir(exist_ok=True)
NAMES=['records','proper_target','autosomes','mapq30','sex_x','sex_y','tlen_disagree']

def sources():
    ring=pd.read_csv(DPA/'samplesheets/Ring1B_instance.csv')
    assert len(ring)==8
    rows=[]
    for r in ring.itertuples():
        f=BAM/Path(r.bamReads).name
        assert f.is_file()
        role='primary' if r.Replicate<=3 else 'earlier_batch'
        assert (role=='primary')==('260810' in f.name)
        rows.append(dict(sample='Ring1B'+r.SampleID,stage='adult',mark='ring',condition=r.Condition,
                         rep=r.Replicate,role=role,bam=str(f),bytes=f.stat().st_size))
    meta=read(R/'investigations/fragments/results/public_metadata.tsv')
    me=meta[meta.xml_title.str.startswith('H3K27me3_early')].copy()
    assert len(me)==8
    for r in me.itertuples():
        f=one(BAM/'P12',f'sorted_{r.public_name}_{r.run_accession}_aligned_reads.bam')
        gt='ctrl' if r.xml_title.endswith('control') else 'mut'
        assert gt.capitalize() in r.public_name
        rows.append(dict(sample=r.public_name,stage='P12',mark='me3',condition=gt,
                         rep=int(r.public_name[-1]),role='primary',bam=str(f),bytes=f.stat().st_size))
    x=pd.DataFrame(rows)
    assert x['sample'].is_unique and x.bam.is_unique
    return x
def independent(bam,frag):
    # Reconstruct mate spans independently in one segment of every autosome.
    rng=np.random.default_rng(24895)
    with pysam.AlignmentFile(str(bam),'rb') as b:
        assert b.has_index()
        assert all(b.get_reference_length(c)==LENGTHS[c] for c in AUTO)
        totals=[]
        for c in AUTO:
            x=int(c[3:])
            region_start=rng.integers(4000000,LENGTHS[c]-4000000)
            end=region_start+300000
            lo=np.searchsorted(frag['ch'],x,'left');hi=np.searchsorted(frag['ch'],x,'right')
            g=frag[lo:hi]
            u,v=np.searchsorted(g['left'],[region_start,end])
            current=g[u:v]
            pairs={}
            for r in b.fetch(c,int(region_start),int(end+65536)):
                if not r.is_proper_pair or r.is_secondary or r.is_supplementary or r.is_unmapped or r.mate_is_unmapped:continue
                if not region_start<=min(r.reference_start,r.next_reference_start)<end:continue
                pairs.setdefault(r.query_name,[]).append(r)
            expected=[]
            for k,lst in pairs.items():
                assert len(lst)==2
                r1,r2=sorted(lst,key=lambda r:r.is_read2)
                assert r1.is_read1 and r2.is_read2
                a=min(r1.reference_start,r2.reference_start);z=max(r1.reference_end,r2.reference_end)
                expected.append((a,z-a,min(r1.mapping_quality,r2.mapping_quality),int(not r1.is_reverse)))
            actual=[(int(t['left']),int(t['span']),int(t['mapq']),int(t['fwd_r1'])) for t in current]
            assert sorted(expected)==actual,(bam,c,len(expected),len(actual))
            totals.append(len(actual))
    return sum(totals)

def collect(r):
    path=Path(r.bam)
    name=r.sample
    print(datetime.now(timezone.utc).isoformat(),name,path,flush=True)
    info=TAB/(name+'_BAM.json')
    dest=OUTPUT/(name+'.parquet')
    if info.is_file():
        meta=json.loads(info.read_text())
        assert meta['bytes']==path.stat().st_size and meta['product_sha']==hash_file(dest)
        print('verified previous',name,flush=True)
        return meta
    if shutil.disk_usage(SCRATCH).free<68*1024**3:raise RuntimeError('storage')
    f=TEMP/(name+'.bin')
    z=subprocess.run([str(RET/'bam_pairs'),str(path),str(f)],stdout=subprocess.PIPE,cwd=TEMP,check=True)
    fields=list(map(int,z.stdout.split()))
    assert len(fields)==len(NAMES)
    counts=dict(zip(NAMES,fields))
    assert f.stat().st_size==counts['autosomes']*DT.itemsize
    x=np.fromfile(f,DT)
    order=np.lexsort(tuple(x[k] for k in ['fwd_r1','mapq','span','left','ch']))
    frag=x[order]
    assert counts['mapq30']==int((frag['mapq']>=30).sum())
    a=independent(path,frag)
    assert a>100
    pq.write_table(pa.table({k:frag[k] for k in ['ch','left','span','mapq','fwd_r1']}),dest,compression='zstd',
               use_dictionary=['ch','span','mapq','fwd_r1'])
    assert pq.ParquetFile(dest).metadata.num_rows==len(frag)
    stats={**r._asdict(),**counts,'span_median':float(np.median(frag['span'])),'source_sha':hash_file(path),
           'product_sha':hash_file(dest),'product_bytes':dest.stat().st_size,'n_check':a}
    save(info,stats)
    f.unlink()
    print('verified',name,counts,'spot pairs checked',a,flush=True)
    return stats
def main():
    d=sources()
    write(d,TAB/'bam_sources.tsv')
    print('reader',hash_file(RET/'bam_pairs'),pysam.__version__,flush=True)
    out=[collect(r) for r in d.itertuples(index=False)]
    write(pd.DataFrame(out),TAB/'bam_verified.tsv')
if __name__=='__main__':main()
