# investigations/nuclear/frank_reads.py
"""Measure independent normal ChIP-seq on both fixed panels of regulatory sites, and gene bodies."""
from measure import *
import pyarrow.parquet as pq
from argparse import ArgumentParser
from time import monotonic
from scipy.stats import spearmanr
import json

HERE=Path(__file__).resolve().parent
TAB=HERE/'results'
STORE=W/'retained/nuclear/single'
SHIFTS={'all75':75,'q75':75,'dedup0':0,'dedup75':75,'dedup125':125}
SIZES=dict(anchor=500)
RNG_SEED=345027


def queries():
    out=[]
    for panel,path in [('frank','development/frank'),('lineage','lineage/loci')]:
        a=pd.read_parquet(W/f'retained/{path}/anchors.parquet',columns=['chrom','center'],use_threads=False)
        assert a.index.equals(pd.RangeIndex(len(a)))
        out.append(a.assign(panel=panel,source_index=a.index,start=a.center-500,end=a.center+501))
    for name in ['genes','ring','ub','atac']:
        x=fetch(name,'body' if name=='genes' else 'near',columns=COLUMNS+['center','row'])
        out.append(x.assign(panel=name,source_index=x.row).drop(columns='row'))
    d=pd.concat(out,ignore_index=True)
    assert d.chrom.isin(AUTO).all() and not d.duplicated(['panel','source_index']).any()
    assert (d.start>=0).all() and (d.end<=d.chrom.map(LENGTHS)).all()
    return d


def relative_spacing(fwd,rev,rng):
    # Excess reverse 5-prime ends downstream of forward ends estimates a typical insert size.
    # Use a bounded sample and compare to distances of the opposite sign.
    f=rng.choice(fwd,min(40000,len(fwd)),replace=False)
    i=np.searchsorted(rev,f-500)
    j=np.searchsorted(rev,f+501)
    n=j-i
    k=np.repeat(np.arange(len(f)),n)
    y=rev[(i-(n.cumsum()-n))[k]+np.arange(len(k))]-f[k]
    assert np.max(abs(y))<=500
    return len(f),np.bincount(y+500,minlength=1001)


def process(row,q,rerun):
    start=monotonic()
    accession=row.accession
    f=STORE/(accession+'.parquet')
    assert hash_file(f)==row.sha256
    dest=STORE/(accession+'_counts.parquet')
    report=STORE/(accession+'_counts.json')
    if rerun and report.is_file():
        r=json.loads(report.read_text())
        assert r['code']==hash_file(Path(__file__)) and r['output']==hash_file(dest)
        print(accession,'verified prior output',flush=True)
        return r
    rng=np.random.default_rng(RNG_SEED+int(accession[3:]))
    data=pq.read_table(f,use_threads=False).to_pandas()
    assert len(data)==row.autosomal and data.mapq.ge(30).sum()==row.mapq30
    assert data.ch.isin(range(1,20)).all()
    hits=np.zeros((len(q),len(SHIFTS)),np.int32)
    lib={k:0 for k in SHIFTS}
    corr=np.zeros(1001,np.int64); nf=0
    direct=0
    for c,idx in q.groupby('chrom').indices.items():
        h=q.iloc[idx]
        a=data.loc[data.ch.eq(int(c[3:]))]
        rev=a.reverse.to_numpy(dtype=bool)
        off=a.start.to_numpy(dtype=int)+np.where(rev,a.span.to_numpy(dtype=int)-1,0)
        valid=a.mapq.ge(30).to_numpy()
        anchor=off+LENGTHS[c]*rev
        distinct=np.zeros(len(a),bool)
        sel=np.flatnonzero(valid)
        distinct[sel[np.unique(anchor[sel],return_index=True)[1]]]=True
        assert np.sum(distinct)<=np.sum(valid)
        n,y=relative_spacing(off[distinct&~rev],np.sort(off[distinct&rev]),rng)
        corr+=y;nf+=n
        d=np.where(rev,-1,1)
        for j,(mode,shift) in enumerate(SHIFTS.items()):
            keep=distinct if mode.startswith('dedup') else valid if mode=='q75' else np.ones(len(a),bool)
            points=off[keep]+shift*d[keep]
            good=(points>=0)&(points<LENGTHS[c])
            points=np.sort(points[good])
            lib[mode]+=len(points)
            left=np.searchsorted(points,h.start.to_numpy())
            right=np.searchsorted(points,h.end.to_numpy())
            hits[idx,j]=right-left
            for l in rng.choice(len(h),2,replace=False):
                v=np.sum((points>=h.start.iat[l])&(points<h.end.iat[l]))
                assert hits[idx[l],j]==v
                direct+=1
    assert lib['all75']==row.autosomal and lib['q75']==row.mapq30
    packed=q.assign(**dict(zip(list(SHIFTS),hits.T)))
    packed.to_parquet(dest,index=False,compression='zstd')
    check=pd.read_parquet(dest,use_threads=False)
    assert packed.equals(check)
    report_data=dict(accession=accession,source=row.sha256,output=hash_file(dest),counts=lib,
                   direct=direct,nf=nf,spacing=corr.tolist(),code=hash_file(Path(__file__)))
    report.write_text(json.dumps(report_data,indent=1)+'\n')
    print(accession,lib,'peak between +80 and +300',np.argmax(corr[580:801])+80,'s',round(monotonic()-start,2),flush=True)
    return report_data


def main():
    p=ArgumentParser()
    p.add_argument('--resume',action='store_true')
    a=p.parse_args()
    m=read(TAB/'frank_realignments.tsv')
    assert m.accession.is_unique and len(m)==4
    q=queries()
    records=[process(t,q,a.resume) for t in m.itertuples()]
    d=pd.DataFrame([dict(accession=z['accession'],source=z['source'],output=z['output'],**z['counts'],
                         reverse_spacing_n=z['nf'],direct=z['direct']) for z in records])
    t=pd.DataFrame(dict(distance=np.arange(-500,501),**{z['accession']:z['spacing'] for z in records}))
    write(d,TAB/'frank_valid_reads.tsv')
    write(t,TAB/'frank_strand_spacing.tsv')
    print(d[['accession','all75','q75','dedup75','direct']])


if __name__=='__main__':main()
