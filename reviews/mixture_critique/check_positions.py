# reviews/mixture_critique/check_positions.py
"""Verify isolated-site coverage on chr19 directly from FASTA and bigWig intervals."""
import hashlib
from pathlib import Path
import os
import numpy as np
import pysam
import pyBigWig as bw

from measurements import OUT,read,save,check
from map_tracks import KEEP


def main():
    chrom='chr19'
    print('pysam',pysam.__version__,'pyBigWig',bw.__version__)
    with pysam.FastaFile(str(Path(os.environ['WORK'])/'reference_data/mm10.fa')) as f:
        seq=f.fetch(chrom).upper().encode()
    print('chr19 uppercase SHA256',hashlib.sha256(seq).hexdigest())
    seq=np.frombuffer(seq,dtype='u1')
    pos=np.flatnonzero((seq[:-1]==ord('C'))&(seq[1:]==ord('G')))
    isolated=np.diff(np.r_[-100,pos,len(seq)+100])>4
    x=pos[isolated[:-1]&isolated[1:]&(pos>1)&(pos+3<len(seq))]
    assert len(x)==493178
    relative=np.arange(-2,4)
    table=read(OUT/'geo_offset_chrom.tsv')
    table=table[(table.chrom==chrom)&(table.group=='genome')]
    fields={};details=[]
    for label,row in zip(['P7_h','P7_m','P21_h','P21_m'],read(OUT/'laas_tracks.tsv').itertuples()):
        path=KEEP/row.track
        check(path,row.sha256)
        with bw.open(str(path)) as handle:
            intervals=np.array(handle.intervals(chrom,0,len(seq)),dtype=float)
        start,end=intervals[:,:2].T.astype('i8')
        assert (start[1:]>=end[:-1]).all() and (end>start).all()
        idx=x[:,None]+relative
        j=start.searchsorted(idx,side='right')-1
        ok=(j>=0)&(end[j]>idx)
        val=np.where(ok,intervals[j,2],np.nan)
        chk=table[table.track==label].set_index('offset').loc[relative]
        np.testing.assert_array_equal(chk.covered,ok.sum(0))
        np.testing.assert_array_equal(chk.positive,(val>0).sum(0))
        fields[label]=val[:,2:4]
        print(label,'intervals',len(start),'width !=1',np.sum(end-start!=1),'max width',np.max(end-start),
              'counts',ok.sum(0))
    for age in ['P7','P21']:
        for strand in [0,1]:
            h=fields[age+'_h'][:,strand]
            m=fields[age+'_m'][:,strand]
            both=np.isfinite(h+m)
            d=h[both]+m[both]-100
            over=d[d>.0001]
            details.append(dict(chrom=chrom,age=age,offset=strand,shared=len(d),
                          above_100=len(over),above_105=(d>5).sum(),above_110=(d>10).sum(),
                          median_excess=np.median(over),max_excess=over.max()))
    print(save(details,'chr19_check.tsv').round(3).to_string(index=False))


if __name__=='__main__':main()
