# investigations/nsd_check/audit.py
"""Test the merged signal's precision, coding and correspondence to mm9 CpGs."""
import os
import sys
import hashlib
from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd
import pyBigWig
import pyarrow as pa
import scipy
pa.set_cpu_count(1)
pa.set_io_thread_count(1)

ROOT=Path(__file__).resolve().parent
R=ROOT.parent
W=Path(os.environ['WORK'])
OUT=ROOT/'results'
SAVE=W/'retained/nsd_check'
AUTO=[f'chr{i}' for i in range(1,20)]
TRACKS=pd.read_csv(R/'inside_genes/results/nsd_cg_download.tsv',sep='\t')
MM9=pd.read_csv(R/'ring_dna/results/mm9_sites.tsv',sep='\t').set_index('chrom')
GROUPS=['ncwt','ncko']
ABSENT=255


def digest(path,check=None,algo='sha256'):
    with open(path,'rb') as f:
        h=hashlib.file_digest(f,algo).hexdigest()
    if check is not None:
        assert h==check, path
    return h


def write(x,file):
    x.to_csv(OUT/file,sep='\t',index=False,float_format='%.12g',na_rep='NA')


def constants(h,group):
    """Estimate a, b, c from three isolated lower positive modes on chr19."""
    observed=np.unique(np.array(h.intervals('chr19'))[:,2])
    assert len(observed)==17 and observed[0]==0
    cap=3*observed[1:4]
    assert (cap>.98).all() and (cap<1).all()
    print(group,'estimated constants',cap)
    rows=[dict(positive='none',contributors=0,expected=0,unscaled=0)]
    for n in (1,2,3):
        for j in range(1,n+1):
            for combo in combinations(range(3),j):
                rows.append(dict(positive=''.join('abc'[i] for i in combo),contributors=n,
                                 expected=cap[list(combo)].sum()/n,unscaled=j/n))
    detail=pd.DataFrame(rows).sort_values('expected').reset_index(drop=True)
    detail['code']=detail.index
    detail['observed']=observed
    detail['group']=group
    detail['residual']=observed-detail.expected
    print(detail)
    assert detail.residual.abs().max()<1e-7 and np.min(np.diff(detail.expected))>2e-7
    return detail


def extract(h,c,levels,group):
    # Zero is encoded as 0, absence as 255. Preserve both through all steps.
    entries=np.array(h.intervals(c),dtype=float)
    pos=entries[:,0].astype('i4')
    val=entries[:,2]
    size=h.chroms(c)
    assert (np.diff(pos)>0).all() and pos.min()>=0 and pos.max()<size
    assert (pos==entries[:,0]).all() and (entries[:,1]-pos==1).all()
    code=np.searchsorted(levels,val)
    np.testing.assert_array_equal(levels[code],val)
    counts=np.bincount(code,minlength=len(levels))
    metrics=dict(chrom=c,group=group,length=size,bases=len(pos),signal=val.sum(),zeros=counts[0],
                 states=(counts>0).sum())
    hist=pd.DataFrame({'chrom':c,'group':group,'code':np.arange(len(levels)),'bases':counts})
    if c in AUTO:
        row=MM9.loc[c]
        assert size==row.length
        f=W/'retained/ring_dna'/f'{c}_mm9.npy'
        digest(f,row.digest)
        cg=np.load(f)
        assert len(cg)==row.cgs
        target=np.column_stack([cg,cg+1]).ravel()
        i=np.searchsorted(target,pos)
        np.testing.assert_array_equal(target[i],pos)
        encoded=np.full(len(target),ABSENT,'u1')
        encoded[i]=code
        encoded=encoded.reshape(-1,2)
        # Direct lookup through a second BigWig interface, including missing bases.
        for offset in (len(cg)//2, len(cg)//3):
            left=int(cg[offset])
            end=int(cg[offset+50])+2
            v=np.array(h.values(c,left,end))
            both=encoded[offset:offset+51].ravel()
            got=np.where(both==ABSENT,np.nan,levels[np.minimum(both,len(levels)-1)])
            np.testing.assert_array_equal(got,v[target[offset*2:(offset+51)*2]-left])
        status=np.sum(encoded!=ABSENT,axis=1)
        metrics.update(reference_cpg=len(cg),unobserved=(status==0).sum(),single=(status==1).sum(),
                       paired=(status==2).sum(),forward=(encoded[:,0]!=ABSENT).sum(),
                       reverse=(encoded[:,1]!=ABSENT).sum(),
                       unequal=((status==2)&(encoded[:,0]!=encoded[:,1])).sum())
        f=SAVE/f'{group}_{c}.npy'
        np.save(f,encoded)
        metrics['sha256']=digest(f)
    print(group,c,len(pos),counts.tolist(),flush=True)
    return metrics,hist


def main():
    print(sys.version,np.__version__,pd.__version__,pa.__version__,scipy.__version__,pyBigWig.__version__)
    tables=[]
    blocks=[]
    totals=[]
    for group in GROUPS:
        rec=TRACKS[TRACKS.file.str.contains(f'_{group}_')].squeeze(axis=0)
        source=W/'downloads/inside_genes'/rec.file
        assert source.stat().st_size==rec.bytes
        print(source,digest(source,rec.sha256))
        with pyBigWig.open(str(source)) as h:
            assert set(h.chroms())==set(AUTO+['chrX','chrY'])
            legend=constants(h,group)
            tables.append(legend)
            header=h.header()
            print(header)
            for c in AUTO+['chrX','chrY']:
                metrics,hist=extract(h,c,legend.observed.to_numpy(),group)
                totals.append(metrics)
                blocks.append(hist)
            assert sum(x['bases'] for x in totals if x['group']==group)==header['nBasesCovered']
    table=pd.concat(tables,ignore_index=True)
    stats=pd.concat(blocks,ignore_index=True)
    stats['scope']=np.where(stats.chrom.isin(AUTO),'autosome',stats.chrom)
    total=stats.groupby(['group','code','scope']).bases.sum().unstack('scope').reset_index()
    write(table.merge(total,validate='1:1'),'encoding.tsv')
    write(stats,'distribution.tsv')
    qc=pd.DataFrame(totals)
    print(qc[qc.chrom.isin(AUTO)].groupby('group').sum(numeric_only=True).T)
    write(qc,'audit.tsv')


if __name__=='__main__':
    main()
