# investigations/nanopore/bed.py
"""Verify all four bedMethyl libraries then retain small, chromosome-keyed count matrices."""
import argparse
from time import monotonic
import subprocess
from data import (np,pd,read,write,hash_file,verify,AUTO,DL,TAB,KEEP,TMP,SAMPLES,COUNT_FIELDS,get_map)
from fetch import disk


def decode(path):
    """Stream validated counts from zlib once. Each block has one chromosome and one row per strand."""
    with subprocess.Popen([TMP/'decode',path],stdout=subprocess.PIPE) as proc:
        seen=set()
        while True:
            line=proc.stdout.readline()
            if not line:break
            chrom,n=line.decode('ascii').strip().split('\t')
            assert chrom not in seen
            seen.add(chrom)
            n=int(n)
            b=proc.stdout.read(36*n)
            assert len(b)==36*n and n>0
            yield chrom,np.frombuffer(b,dtype='<u4').reshape(n,9)
        if proc.wait()!=0: raise subprocess.CalledProcessError(proc.returncode,proc.args)
        assert set(AUTO)<=seen


def reference_qc(chrom,a):
    file=verify(TMP/'reference'/f'{chrom}.npz',TAB/'mm39.tsv','chrom',value=chrom)
    with np.load(file) as x:
        cg=x['cg']
        masks=x['bits']
    pos=a[:,0].astype('i4')
    strand=a[:,1].astype('i1')
    assert (np.diff(pos)>0).all() and (strand<=1).all()
    dyads=pos-strand
    idx=np.searchsorted(cg,dyads)
    # Every + row must point to a reference C and every − to its adjacent G.
    np.testing.assert_array_equal(cg[idx],dyads)
    visibility=np.bincount(masks[idx],minlength=4)
    forward=strand==0
    p=dyads[forward]
    q=dyads[~forward]
    shared=np.intersect1d(p,q,assume_unique=True)
    paired=len(shared)
    assert paired<=len(p) and paired<=len(q)
    return dict(n_strands=len(a),pairs=paired,plus_only=len(p)-paired,minus_only=len(q)-paired,
                visible=visibility[0],mask_C=visibility[1],mask_G=visibility[2],mask_both=visibility[3])


def align(chrom,a,sample):
    pos10,pos39,steps,visible,_=get_map(chrom)
    assert (a[:,2:]<=np.iinfo('u2').max).all()
    counts=np.zeros((len(pos10),2,len(COUNT_FIELDS)),dtype='u2')
    coord=a[:,0].astype('i4')
    for field in [0,1]:
        # mm10 plus is mm39 minus exactly where the chain inverts.
        strand=(field^(steps<0)).astype('i4')
        requested=pos39+strand
        idx=np.searchsorted(coord,requested)
        ok=(idx<len(coord))&(steps!=0)
        idx[~ok]=0
        ok&=coord[idx]==requested
        np.testing.assert_array_equal(a[idx[ok],1],strand[ok])
        counts[ok,field]=a[idx[ok],2:]
    valid=counts[:,:,:3].sum(axis=2,dtype='i4')
    observed=valid>0
    hidden=np.count_nonzero(~visible&observed.any(axis=1))
    disk(100*2**20)
    out=KEEP/sample/f'{chrom}.npz'
    np.savez_compressed(out,counts=counts,fields=COUNT_FIELDS,sample=sample)
    with np.load(out) as x:
        np.testing.assert_array_equal(counts,x['counts'])
    return dict(chrom=chrom,lab_dyads=len(pos10),exact=(steps!=0).sum(),visible=visible.sum(),
                masked_observed=hidden,plus=observed[:,0].sum(),minus=observed[:,1].sum(),
                any_strand=observed.any(1).sum(),both=observed.all(1).sum(),both5=(valid.min(1)>=5).sum(),
                calls=valid.sum(),sha256=hash_file(out),bytes=out.stat().st_size)


def run(sample):
    source=read(TAB/'samples.tsv')
    row=source.loc[source['sample']==sample].iloc[0]
    fname=row['name']
    file=verify(DL/fname,TAB/'downloads.tsv')
    assert file.stat().st_size==row.bytes
    print('reading',sample,file,flush=True)
    (KEEP/sample).mkdir(exist_ok=True)
    obs=[]
    stats=[]
    hist=np.zeros(65536,dtype='i8')
    t=monotonic()
    for chrom,a in decode(file):
        depth=a[:,2:5].sum(1,dtype='i4')
        assert depth.min()>0 and depth.max()<len(hist)
        hist+=np.bincount(depth,minlength=len(hist))
        q=reference_qc(chrom,a)
        if chrom in AUTO:stats.append(align(chrom,a,sample))
        row=dict(chrom=chrom,autosome=chrom in AUTO,**q,max_depth=depth.max())
        for b,threshold in [('',1),('_d5',5)]:
            ix=depth>=threshold
            totals=a[ix,2:].sum(axis=0,dtype='i8')
            row['strands'+b]=ix.sum()
            row['valid'+b]=depth[ix].sum()
            row.update({key+b:v for key,v in zip(COUNT_FIELDS,totals)})
        obs.append(row)
        if chrom in AUTO or len(a)>5000:
            print(chrom,round(monotonic()-t,2),'s',q,'calls',row['valid'],flush=True)
    data=pd.DataFrame(obs)
    mapped=pd.DataFrame(stats)
    assert len(mapped)==len(AUTO)
    assert data.n_strands.sum()==hist.sum()
    print(data.sum(numeric_only=True))
    print(mapped.sum(numeric_only=True))
    tail=np.flatnonzero(hist)
    write(pd.DataFrame(dict(depth=tail,n=hist[tail])),TAB/(sample+'_depth.tsv'))
    write(data,TAB/(sample+'_bed.tsv'))
    write(mapped,TAB/(sample+'_counts.tsv'))


def report():
    lines=(DL/'supplement_tables.txt').read_text().split('\n')
    tab1=[line.split('\t') for line in lines[2:6]]
    k=lines.index('S2')
    tab2=[line.split('\t') for line in lines[k+3:k+7]]
    rows=[]
    for i,s in enumerate(SAMPLES):
        depth=read(TAB/(s+'_depth.tsv'))
        table=read(TAB/(s+'_bed.tsv'))
        assert int((depth.n*depth.depth).sum())==table.valid.sum()
        assert (table[['mask_C','mask_G','mask_both']].sum(axis=1)+table.visible==table.n_strands).all()
        for suffix,threshold in [('',1),('_d5',5)]:
            n=table['valid'+suffix].sum()
            vals=[table[key+suffix].sum() for key in COUNT_FIELDS]
            assert sum(vals[:3])==n
            d=depth[depth.depth>=threshold]
            ranks=[(d.n.sum()-1)//2,d.n.sum()//2]
            median=d.depth.to_numpy()[np.searchsorted(d.n.cumsum().values,ranks,side='right')].mean()
            m,h=100*vals[1]/n,100*vals[0]/n
            row=dict(sample=s,minimum=threshold,bed_lines_all_depths=2*table.n_strands.sum(),
                     covered_strands=d.n.sum(),pairs_all_depths=table.pairs.sum(),masked_all_depths=table.n_strands.sum()-table.visible.sum(),
                     calls=n,**dict(zip(COUNT_FIELDS,vals)),median=median,pct_M=m,pct_H=h,
                     reported_median=int(tab1[i][-1]),reported_calls=int(tab2[i][-3].replace(',','')),
                     reported_M=float(tab2[i][-2]),reported_H=float(tab2[i][-1]))
            rows.append(row)
    summary=pd.DataFrame(rows)
    write(summary,TAB/'public_totals.tsv')
    print(summary.to_string(index=False))


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('mode',choices=['all','report',*SAMPLES])
    arg=parser.parse_args().mode
    if arg=='all':
        for s in SAMPLES:run(s)
        report()
    elif arg=='report': report()
    else: run(arg)
