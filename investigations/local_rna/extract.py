# investigations/local_rna/extract.py
"""Count stranded RNA fragments and non-padded aligned bases from indexed original STAR BAMs."""
from common import R,W,L,AUTO,LENGTHS,read,write,hash_file
from pathlib import Path
from collections import defaultdict,Counter
from concurrent.futures import ThreadPoolExecutor
from time import monotonic
import argparse
import json
import numpy as np
import pandas as pd
import pysam

HERE = Path(__file__).resolve().parent
RES = HERE / 'results'
STORE = W / 'retained/local_rna'
RNA = R / 'investigations/rna/tables'
BAMDIR = L / 'rnaseq/mouse/aligned'
STRANDS = ['+','-']
WINDOW = 5000
BIN = 250
REGIONS = {
    'core':(-500,500), 'core2kb':(-1000,1000),
    'left':(-500,0), 'right':(0,500),
    'left_flank':(-2000,-500),'right_flank':(500,2000),
    'left_far':(-5000,-2000),'right_far':(2000,5000),
}
BINS = [(p,p+BIN) for p in range(-WINDOW,WINDOW,BIN)]


def filter_read(r):
    return (not(r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_qcfail
        or r.mate_is_unmapped) and r.is_paired and r.is_read1 != r.is_read2
        and r.reference_id == r.next_reference_id and r.has_tag('NH') and r.get_tag('NH')==1
        and r.mapping_quality>=30)


def pair_key(r):
    # Position of mate 1 and mate 2 respectively; distinct-start sensitivity, not molecular identification.
    return (r.reference_start,r.next_reference_start) if r.is_read1 else (r.next_reference_start,r.reference_start)


def strand_of(r):
    # Library is ISR: mate 1 reverse to transcript; mate 2 same strand as transcript.
    return '+' if r.is_read1==r.is_reverse else '-'


def merge(blocks):
    out=[]
    for a,b in sorted(blocks):
        if out and a<=out[-1][1]:
            out[-1]=(out[-1][0],max(b,out[-1][1]))
        else:
            out.append((a,b))
    return out


def cigar_junctions(r):
    p=r.reference_start
    ops=r.cigartuples
    for i,(op,n) in enumerate(ops):
        if op==3 and 0<i<len(ops)-1:
            a,b=ops[i-1],ops[i+1]
            # At least 8 immediately adjacent aligned reference bases on each side.
            if a[0] in (0,7,8) and b[0] in (0,7,8) and a[1]>=8 and b[1]>=8:
                yield p,p+n
        if op in (0,2,3,7,8):p+=n
    assert p==r.reference_end


def local(h,chrom,center):
    """Counts on a 10 kb window. A fragment may overlap multiple subintervals."""
    fragments = {}
    qc = Counter()
    for r in h.fetch(chrom,center-WINDOW,center+WINDOW):
        qc['fetched']+=1
        if not filter_read(r):continue
        qc['eligible']+=1
        if r.is_duplicate: qc['flagged_dup']+=1
        strand = strand_of(r)
        pos = pair_key(r)
        q = fragments.setdefault(r.query_name, [strand,pos,[],set(),False])
        if q[0]!=strand or q[1]!=pos:
            q[-1]=True
            qc['inconsistent_mates']+=1
            continue
        q[2].extend(r.get_blocks())
        q[3].update(cigar_junctions(r))
    counts = np.zeros((2,len(REGIONS)),dtype=np.int32)
    distinct = [[set() for _ in REGIONS] for _ in STRANDS]
    base = np.zeros((2,len(BINS)),dtype=np.int32)
    junc = Counter()
    jdist = defaultdict(set)
    for strand,pos,blocks,junctions,bad in fragments.values():
        if bad:continue
        ss=STRANDS.index(strand)
        b=merge([(max(a-center,-WINDOW),min(b-center,WINDOW)) for a,b in blocks
                 if a<center+WINDOW and b>center-WINDOW])
        if len(b):
            qc['fragments_with_local_aligned_bases']+=1
            for i,(lo,hi) in enumerate(REGIONS.values()):
                if any(a<hi and b>lo for a,b in b):
                    counts[ss,i]+=1
                    distinct[ss][i].add(pos)
            # This is per fragment union of aligned reference bases. The same base in two overlapping
            # mates contributes once per fragment. Insertions/deletions and N intervals are not coverage.
            for a,b in b:
                for i in range((a+WINDOW)//BIN,(b-1+WINDOW)//BIN+1):
                    lo,hi=BINS[i]
                    base[ss,i]+=min(b,hi)-max(a,lo)
        for left,right in junctions:
            if min(abs(left-center),abs(right-center))<=WINDOW:
                key=(strand,left,right)
                junc[key]+=1
                jdist[key].add(pos)
    distinct=np.array([[len(p) for p in q] for q in distinct],dtype=np.int32)
    assert (distinct<=counts).all()
    j={k:(v,len(jdist[k])) for k,v in junc.items()}
    return counts,distinct,base,j,qc


def extract_sample(meta,sites):
    name=meta.public_name
    bam=BAMDIR/f'{name}_Aligned.sortedByCoord.out.bam'
    idx=Path(str(bam)+'.bai')
    stem=STORE/name
    products=[stem.with_suffix('.counts.tsv.gz'),stem.with_suffix('.profiles.npz'),stem.with_suffix('.junctions.tsv.gz')]
    audit=stem.with_suffix('.json')
    state=dict(sample=name,accession=meta.accession,bam=str(bam),bam_bytes=bam.stat().st_size,
        bam_mtime_ns=bam.stat().st_mtime_ns,index_bytes=idx.stat().st_size,
        index_mtime_ns=idx.stat().st_mtime_ns,site_set_sha=hash_file(RES/'sites.tsv'),program_sha=hash_file(__file__))
    if audit.exists():
        saved=json.loads(audit.read_text())
        assert all(saved[k]==v for k,v in state.items()),f'Source or code changed: {name}'
        assert all(hash_file(p)==saved['output_hashes'][p.name] for p in products)
        return saved
    print('begin',name,flush=True)
    counts=[]; junc=[]; profiles=[]; audit_qc=Counter(); t=monotonic()
    with pysam.AlignmentFile(bam,'rb') as h:
        assert h.has_index()
        assert all(h.get_reference_length(c)==LENGTHS[c] for c in AUTO)
        state['mapped_records']=h.mapped
        state['unmapped_records']=h.unmapped
        state['references']=[(c,h.get_reference_length(c)) for c in AUTO]
        for site in sites.itertuples():
            n,u,base,j,qc=local(h,site.chrom,site.center)
            profiles.append(base)
            audit_qc.update(qc)
            record=dict(site_id=site.site_id,sample=name)
            for ss,st in enumerate(['plus','minus']):
                for i,reg in enumerate(REGIONS):
                    record[st+'_'+reg]=int(n[ss,i])
                    record[st+'_'+reg+'_distinct']=int(u[ss,i])
            counts.append(record)
            for (strand,left,right),(cnt,uniq) in j.items():
                junc.append(dict(site_id=site.site_id,sample=name,chrom=site.chrom,strand=strand,
                   left=left,right=right,fragments=cnt,distinct=uniq,center=site.center))
    df=pd.DataFrame(counts)
    assert len(df)==len(sites)
    assert np.array_equal(df.site_id,sites.site_id)
    assert audit_qc['inconsistent_mates']==0, audit_qc
    jdf=pd.DataFrame(junc,columns=['site_id','sample','chrom','strand','left','right','fragments','distinct','center'])
    dpath,bpath,jpath=products
    write(df,dpath,compression='gzip')
    np.savez_compressed(bpath,site_id=sites.site_id.to_numpy(dtype=str),base=np.stack(profiles),bins=np.array(BINS))
    write(jdf,jpath,compression='gzip')
    state['qc']=dict(audit_qc)
    state['n_junction_rows']=len(jdf)
    state['output_hashes']={p.name:hash_file(p) for p in products}
    partial = audit.with_suffix('.partial')
    partial.write_text(json.dumps(state,indent=2)+'\n')
    partial.replace(audit)
    print('complete',name,'seconds',round(monotonic()-t,1),'QC',audit_qc,flush=True)
    return state


def main(threads,sample):
    sites=read(RES/'sites.tsv')
    meta=read(RNA/'public_rnaseq_biology.tsv')
    meta=meta[meta.stage.eq('adult')].sort_values('public_name')
    assert meta.condition.value_counts().to_dict()=={'ctrl':7,'mut':7}
    if sample:
        meta=meta[meta.public_name.eq(sample)]
        assert len(meta)==1
    with ThreadPoolExecutor(threads) as pool:
        records=list(pool.map(lambda row:extract_sample(row,sites),meta.itertuples()))
    if sample: return
    all_counts=[];all_junc=[];all_base=[]
    for name in meta.public_name:
        stem=STORE/name
        all_counts.append(read(stem.with_suffix('.counts.tsv.gz')))
        all_junc.append(read(stem.with_suffix('.junctions.tsv.gz')))
        with np.load(stem.with_suffix('.profiles.npz')) as z:
            assert np.array_equal(z['site_id'],sites.site_id)
            assert np.array_equal(z['bins'],BINS)
            all_base.append(z['base'])
    counts=pd.concat(all_counts,ignore_index=True)
    assert len(counts)==len(sites)*14
    write(counts,RES/'counts.tsv.gz',compression='gzip')
    write(pd.concat(all_junc,ignore_index=True),RES/'junctions.tsv.gz',compression='gzip')
    np.savez_compressed(RES/'profiles.npz',site_id=sites.site_id.to_numpy(dtype=str),
        sample=meta.public_name.to_numpy(dtype=str),base=np.stack(all_base,axis=1),bins=np.array(BINS))
    (RES/'bam_inputs.json').write_text(json.dumps(records,indent=2)+'\n')
    print('all complete',len(counts),'site-samples',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--threads',type=int,choices=[1,2],default=2)
    p.add_argument('--sample')
    a=p.parse_args()
    main(a.threads,a.sample)
