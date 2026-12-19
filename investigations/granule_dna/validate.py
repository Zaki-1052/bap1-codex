# investigations/granule_dna/validate.py
"""Reconstruct each example event from the read pair and mm10 genomic string."""
from raw import *
from collections import defaultdict
import pysam

COLUMNS=['spot','mate','block','chr','reverse','pos','left','length','offset','cycle','quality','retained']
DNA=str.maketrans('ACGT','TGCA')


def rc(s):
    return s[::-1].translate(DNA)


def sequence(fa,chr_id,start,end,minus):
    c=f'chr{chr_id}'
    n=LENGTHS[c]
    if minus:return rc(fa.fetch(c,n-end,n-start).upper())
    return fa.fetch(c,start,end).upper()


def example(r,fa):
    p=locate(r.run,1)
    rec=json.loads((p/'receipt.json').read_text())
    assert rec['spec']['run']==r.run and rec['spec']['first']==1 and rec['spec']['last']==DRAWS
    assert rec['spec']['example']==EXAMPLE
    assert all(hash_file(p/k)==v for k,v in rec['parts'].items())
    with (p/'probe.tab').open() as f:source=[line.rstrip('\n').split('\t') for line in f]
    assert len(source)==EXAMPLE
    assert all(len(row)==3 and int(row[0])==i+1 and len(row[1])==len(row[2])==302 for i,row in enumerate(source))
    t=read(p/'crosscheck.tsv',header=None,names=COLUMNS)
    assert len(t)>500 and not t.duplicated(['spot','mate','cycle']).any()
    coords=t[['spot','chr','reverse','left','length']].drop_duplicates()
    rejected=set(coords.loc[coords.spot.duplicated(keep=False),'spot'])
    data=defaultdict(list);confirm=0
    for x in t.itertuples():
        j,letters,phred=source[x.spot-1]
        assert int(j)==x.spot and x.mate in [0,1]
        assert 74<=x.length<=1000
        c=sequence(fa,x.chr,x.left,x.left+x.length,x.reverse)
        assert x.cycle==(x.offset if x.mate==0 else x.length-1-x.offset)
        p0=x.left+x.offset
        assert x.pos==(p0 if not x.reverse else LENGTHS['chr'+str(x.chr)]-2-p0)
        assert c[x.offset:x.offset+2]=='CG'
        m=x.mate
        q=ord(phred[151*m+x.cycle])-33
        base=letters[151*m+x.cycle]
        if m==1:base=rc(base)
        assert q==x.quality and q>=20 and base in ['C','T'] and x.retained==(base=='C')
        start=6 if m==0 else 10
        lo=start+25*x.block
        hi=lo+64
        assert lo+19+int(m)<=x.cycle<lo+44+int(m)
        motif=letters[151*m+lo:151*m+hi]
        genome=c[lo:hi] if m==0 else c[x.length-hi:x.length-lo]
        if m==1:motif=rc(motif)
        assert len(genome)==len(motif)==64
        assert all(g==b or (g=='C' and b=='T') for g,b in zip(genome,motif,strict=True))
        if m==0:
            raw=rc(letters[151+30:151+54])
            partner=c[x.length-54:x.length-30]
        else:
            raw=letters[26:50]
            partner=c[26:50]
        assert raw.replace('C','T')==partner.replace('C','T') and 'N' not in raw
        if x.spot in rejected:continue
        key=(x.pos<<32)+(x.reverse<<31)+(x.offset<<21)+(x.length<<11)
        key+=1024*x.retained+512*x.mate+128*x.block+q
        data[x.chr].append(key)
        confirm+=1
    for k,z in data.items():
        v=np.fromfile(p/f'chr{k}.ev',dtype='<u8',count=len(z))
        np.testing.assert_array_equal(v,np.asarray(z,dtype='<u8'))
    assert len(data)==19
    clean=t[~t.spot.isin(rejected)]
    dup=clean.duplicated(['spot','pos'],keep=False)
    check=clean[dup].groupby(['spot','pos']).retained.agg(['size','sum'])
    assert check['size'].eq(2).all()
    print(r.run,len(t),confirm,len(rejected),len(check),int((check['sum']==1).sum()),flush=True)
    return dict(run=r.run,GSM=r.gsm,channel=r.channel,stage=r.stage,example_pairs=len(source),
           events_checked=len(t),agreeing_events=confirm,overlap=len(check),
           mate_disagrees=int((check['sum']==1).sum()),excluded_pairs=len(rejected),
           reverse=int(clean.reverse.sum()),forward=int((1-clean.reverse).sum()),
           positive=int(clean.retained.sum()),negative=int((1-clean.retained).sum()))


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('stage',choices=['BS','all'])
    mode=p.parse_args().stage
    runs=read(TAB/'runs.tsv')
    if mode=='BS':runs=runs[runs.channel==mode]
    with pysam.FastaFile(str(FA)) as genome:
        stats=[example(row,genome) for row in runs.itertuples()]
    write(pd.DataFrame(stats),TAB/f'event_checks_{mode}.tsv')
