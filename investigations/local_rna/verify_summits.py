# investigations/local_rna/verify_summits.py
"""Independent query-name counts at selected sites, library strandedness and read-length diagnostics."""
from common import R,L,read,write
from pathlib import Path
import numpy as np
import pandas as pd
import pysam

HERE=Path(__file__).resolve().parent
RES=HERE/'results'
BAM=L/'rnaseq/mouse/aligned'
SEED=2218

if __name__=='__main__':
    sites=read(RES/'sites.tsv')
    count=read(RES/'counts.tsv.gz')
    q=count.assign(total=count.plus_core+count.minus_core).groupby('site_id').total.sum()
    rng=np.random.default_rng(SEED)
    sel=np.unique(np.r_[rng.choice(sites.site_id,50,replace=False),q.nlargest(20).index.values])
    checks=[];lengths=[]
    for sample in ['RNAseqLateCtrl1','RNAseqLateMut3']:
        expected=count[count['sample'].eq(sample)].set_index('site_id')
        with pysam.AlignmentFile(BAM/f'{sample}_Aligned.sortedByCoord.out.bam','rb') as h:
            obs_read=[]
            for site in sites[sites.site_id.isin(sel)].itertuples():
                strands={'+':set(),'-':set()}
                for r in h.fetch(site.chrom,site.center-500,site.center+500):
                    f=r.flag
                    if f & (4|8|256|512|2048):continue
                    if not f & 1 or bool(f&64)==bool(f&128) or r.reference_id!=r.next_reference_id:continue
                    if not r.has_tag('NH') or r.get_tag('NH')!=1 or r.mapping_quality<30:continue
                    # Explicit ISR orientation and matched reference-aligned position check.
                    strand='+' if ((f&64 and f&16) or (f&128 and not f&16)) else '-'
                    if any(p is not None and site.center-500<=p<site.center+500
                           for p in r.get_reference_positions(full_length=True)):
                        strands[strand].add(r.query_name)
                    obs_read.append(r.query_length)
                z=expected.loc[site.site_id]
                rec=dict(sample=sample,site_id=site.site_id,plus_direct=len(strands['+']),
                         minus_direct=len(strands['-']),plus_expected=z.plus_core,minus_expected=z.minus_core)
                checks.append(rec)
            counts=pd.Series(obs_read).value_counts().sort_index()
            for length,n in counts.items():lengths.append(dict(sample=sample,query_length=length,records=n))
    z=pd.DataFrame(checks)
    write(z,RES/'summit_direct_check.tsv')
    write(pd.DataFrame(lengths),RES/'read_lengths.tsv')
    assert (z.plus_direct==z.plus_expected).all() and (z.minus_direct==z.minus_expected).all()
    print(len(z),'direct site/sample tests,',z.plus_direct.sum()+z.minus_direct.sum(),'fragments all agree')
