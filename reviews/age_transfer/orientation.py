# reviews/age_transfer/orientation.py
"""Check genomic orientation in both mates and recount chr18 from the packed calls."""
from collections import defaultdict
from itertools import product
import json
import numpy as np
import pandas as pd
import pysam
from recount import W,G,OUT,tsv,check,sha,LEVELS

BLOCKS=W/'retained/granule_dna/blocks'
TARGET='chr18'


def probe(run,fa):
    directory=BLOCKS/run/'1'
    receipt=json.loads((directory/'receipt.json').read_text())
    for f in ('crosscheck.tsv','probe.tab'):
        assert sha(directory/f)==receipt['parts'][f]
    with (directory/'probe.tab').open() as f:
        reads={int(k):(v,w) for k,v,w in (line.rstrip().split('\t') for line in f)}
    names='spot mate block ctg strand pos left span offset cycle quality retained'.split()
    panel=pd.read_csv(directory/'crosscheck.tsv',sep='\t',header=None,names=names)
    excluded=panel.groupby('spot')[['ctg','strand','left','span']].nunique().max(axis=1)
    usable=panel[~panel.spot.isin(excluded.index[excluded>1])]
    inspected=[]
    for key,rows in usable.groupby(['strand','mate','retained']):
        keep=rows.iloc[np.linspace(0,len(rows)-1,min(16,len(rows)),dtype=int)]
        for r in keep.itertuples():
            seq,qual=reads[r.spot]
            contig='chr'+str(r.ctg)
            assert fa.fetch(contig,r.pos,r.pos+2).upper()=='CG'
            # Start from the forward chromosome, without reorienting the
            # reference. A minus event's physical cytosine is one base later.
            forward=r.pos+r.strand
            start=r.left if not r.strand else fa.get_reference_length(contig)-r.left-r.span
            cycle=(r.span-1-(forward-start)) if (r.mate!=r.strand) else (forward-start)
            assert cycle==r.cycle
            i=151*r.mate+cycle
            expected=('TC' if r.mate==0 else 'AG')[r.retained]
            assert seq[i]==expected and ord(qual[i])-33==r.quality
        inspected.append(dict(run=run,strand=key[0],mate=key[1]+1,retained=key[2],checked=len(keep)))
    assert len(inspected)==8
    return inspected


def recount():
    print('pysam',pysam.__version__)
    logs=tsv(G/'raw_inputs_all.tsv')
    checks=[]
    ref=W/'reference_data/mm10.fa'
    assert ref.with_suffix('.fa.fai').exists()
    with pysam.FastaFile(str(ref)) as fasta:
        for run in sorted(logs.run.unique()):
            checks.extend(probe(run,fasta))
        length=fasta.get_reference_length(TARGET)
    print('orientation checks',sum(x['checked'] for x in checks))
    pd.DataFrame(checks).to_csv(OUT/'probes.tsv',sep='\t',index=False)
    with np.load(check(W/'retained/granule_dna/panels/all'/(TARGET+'.npz'))) as archive:
        pos=archive['site']
        observed=archive['counts'][list(archive['rules']).index('main')]
        assert archive['levels'].tolist()==LEVELS
    by_pos={int(p):j for j,p in enumerate(pos)}
    counts=np.zeros(observed.shape,dtype='i4')
    for k,(age,assay) in enumerate(LEVELS):
        seen=set()
        calls=0
        subset=logs[(logs.stage==age)&(logs.chemical==assay)].sort_values(['run','first'])
        for row in subset.itertuples():
            folder=BLOCKS/row.run/str(row.first)
            file=folder/(TARGET+'.ev')
            assert sha(file)==json.loads((folder/'receipt.json').read_text())['parts'][file.name]
            packed=np.fromfile(file,dtype='<u8')
            keep=np.isin(packed>>32,pos.astype(np.uint64),kind='sort')
            for raw in packed[keep].tolist():
                site,lower=divmod(raw,2**32)
                strand,lower=divmod(lower,2**31)
                offset,lower=divmod(lower,2**21)
                span,lower=divmod(lower,2**11)
                retained=lower//1024
                assert 0<=offset<span<=1000
                left=site-offset if strand==0 else site+2+offset-span
                assert 0<=left<=length-span
                name=(site,strand,left,left+span)
                if name in seen:
                    continue
                seen.add(name)
                counts[by_pos[site],k,strand,retained]+=1
                calls+=1
        print(TARGET,age,assay,calls,'retained',counts[:,k,:,1].sum())
    np.testing.assert_array_equal(counts,observed)
    print('exact count agreement',counts.shape,'calls',counts.sum())


if __name__=='__main__':
    recount()
