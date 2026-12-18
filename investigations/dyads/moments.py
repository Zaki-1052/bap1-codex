# investigations/dyads/moments.py
"""Exact second moments, preserving every library separately before contrasting pools."""
from measure import *
from argparse import ArgumentParser
from time import monotonic

HERE=Path(__file__).resolve().parent
TAB=HERE/'results'
TMP=W/'retained/dyads'
BIO=qc_samples()
assert BIO.stage.tolist()==['P12']*8+['adult']*8
assert BIO.condition.tolist()==(['control']*4+['mutant']*4)*2
assert BIO.sex.tolist()==(['female']*2+['male']*2)*4
assert BIO.batch.tolist()==[3]*8+[1,2]*4
SCALES=[25000,5000,1000,200]


def panels():
    """Separate whole-locus groups and paired windows. No selection on adult modification effects."""
    genes=fetch('genes',columns=COLUMNS+['clean','ncg','gene_id','overlapping_gene'])
    g=genes[genes.clean & genes.ncg.ge(20)].copy()
    assert len(g)==17635
    yield 'genes',g
    yield 'no_gene_overlap',g[~g.overlapping_gene]
    yield 'long_genes',g[g.end-g.start>=100000]
    # Control activity reference, nominal P20. The broad quintiles do not condition on any DNA call.
    d=read(HERE.parent/'progression/results/reference_signal.tsv.gz').query("panel=='genes'").set_index('id')
    g['d14']=d.loc[g.gene_id,'d14'].to_numpy()
    assert np.isfinite(g.d14).all()
    group=pd.qcut(g.d14,5,labels=False)
    for i in [0,4]:yield 'P20_Q'+str(i+1),g[group.eq(i)]
    a=read(HERE.parent/'progression/results/switch_genes.tsv.gz')
    ids=a.loc[a.early_class,'id']
    b=g[g.gene_id.isin(ids)].copy()
    assert len(b)==len(ids)==1221
    r=pd.qcut(b.d14,5,labels=False)
    for i in [0,4]:yield 'P12_called_P20_Q'+str(i+1),b[r.eq(i)]
    x=pd.read_parquet(W/'retained/contacts/multi25.parquet',columns=COLUMNS+['clean','ncg'],use_threads=False)
    x=x[x.clean&x.ncg.ge(20)].copy()
    assert len(x)==87779 and not x.duplicated(COLUMNS).any()
    assert x.start.mod(25000).eq(0).all() and (x.end-x.start).eq(25000).all()
    yield 'grid',x
    for name in ['atac','ub','ring','ac','me3']:
        w=pd.read_parquet(W/f'retained/spatial/{name}.parquet',use_threads=False)
        for direction in ['gain','loss','other']:
            u=w[w.selected & w.direction.eq(direction)].copy()
            yield name+'_'+direction,u
            if name=='atac' and direction!='other':
                yield name+'_'+direction+'_isolated',u[u.isolated]
                yield name+'_'+direction+'_distal',u[(u.tss_dist>2000)&~u.cgi]
    t=pd.read_parquet(W/'retained/development/frank/anchors.parquet',use_threads=False)
    for direction in ['Early','Late','Both']:
        yield 'frank_'+direction,t[t.clean&t.distal&t.ac_class.eq(direction)]


def grid(chrom,mode):
    with np.load(C/f'{chrom}.npz') as f:
        assert np.array_equal(f['sample_id'],BIO.sample_id)
        rates=f['rates']
        obs=(rates>=0).all(axis=(1,2))
        pos=f['pos'][obs]
        y=rates[obs].astype(np.float64)/10
    if mode=='fractions':
        return pos,y.reshape(-1,32)
    raise ValueError(mode)


def members(pos,a,b):
    """Index reference dyads in intervals including multiple occurrences for overlapping loci."""
    i=np.searchsorted(pos,a)
    j=np.searchsorted(pos,b)
    n=j-i
    assert (n>=0).all()
    region=np.repeat(np.arange(len(i)),n)
    ix=np.arange(len(region))+(i-(np.cumsum(n)-n))[region]
    assert np.all((pos[ix]>=a[region]) & (pos[ix]<b[region]))
    return region,ix


def positions(pos,t,window):
    if window=='body':
        r,k=members(pos,t.start.to_numpy(),t.end.to_numpy())
        expected=t.ncg.to_numpy()
    else:
        u=t.center.to_numpy()
        if window=='core':
            r,k=members(pos,u-200,u+201)
        elif window=='flank':
            r,k=members(pos,u-2000,u+2001)
            keep=np.abs(pos[k]-u[r])>500
            r,k=r[keep],k[keep]
        else:raise ValueError(window)
        expected=t['n_'+window].to_numpy() if 'n_'+window in t else None
    n=np.bincount(r,minlength=len(t))
    if expected is not None:np.testing.assert_array_equal(n,expected)
    return r,k,n


def second(x,w=None):
    if w is None:return x.T@x
    assert np.ndim(w)==1 and len(w)==len(x) and (w>=0).all()
    return (x*w[:,None]).T@x


def locus_moments(x,r,n):
    """Give each observed locus one vote. Use a second group requiring at least two sites."""
    nonempty=n>0
    n=n[nonempty]
    assert len(n) and n.sum()==len(x)
    start=np.cumsum(n)-n
    mean=np.add.reduceat(x,start,axis=0)/n[:,None]
    # Every site is seen in 16 pools. No locus-specific missing values are imputed.
    weight=np.repeat(1./n,n)
    a=second(x,weight)
    b=second(mean)
    yield 'all','site',len(n),len(x),a
    yield 'all','locus',len(n),len(x),b
    yield 'all','mean',len(n),len(x),mean.sum(axis=0)
    sel=n>=2
    if not sel.any():return
    if sel.all():
        v=a
        p=b
    else:
        # A one-dyad locus contributes the same matrix to both quantities.
        singles=second(mean[~sel])
        v=a-singles
        p=b-singles
    count=int(sel.sum())
    sites=int(n[sel].sum())
    # Within-locus product with replacement is exactly the product of the means.
    # Without replacement, sum of i != j products is the product of two sums
    # less the sum of the site products. Divide by the number of ordered pairs.
    mult=np.divide(1.,n-1,out=np.zeros_like(n,dtype=float),where=sel)
    other=second(mean,mult*n)-second(x,weight*np.repeat(mult,n))
    yield 'multi','site',count,sites,v
    yield 'multi','locus',count,sites,p
    yield 'multi','other',count,sites,other
    yield 'multi','mean',count,sites,mean[sel].sum(axis=0)
    # When n is small, check the identity against explicit pairing on all nonempty intervals.
    if len(x)<4000 and n.max()<40:
        brute=np.zeros((32,32))
        for left,num in zip(start,n):
            if num<2:continue
            f=x[left:left+num]
            brute+=f.T@(np.ones((num,num))-np.eye(num))@f/(num*(num-1))
        np.testing.assert_allclose(brute,other,atol=1.e-6,rtol=1.e-8)


def nested(pos,x):
    """Dyad-weighted decomposition. Every sub-bin retains its parent sites with their original weights."""
    assert (np.diff(pos)>0).all()
    n=len(x)
    for width in SCALES:
        index=pos//width
        i=np.r_[0,np.flatnonzero(np.diff(index)!=0)+1]
        count=np.diff(np.r_[i,len(index)])
        y=np.add.reduceat(x,i,axis=0)
        gram=second(y,1./count)
        np.testing.assert_allclose(y.sum(axis=0),x.sum(axis=0),rtol=1.e-8)
        yield 'dyad_weighted',str(width),n,n,gram,len(count)
    yield 'dyad_weighted','site',n,n,second(x),len(x)
    yield 'dyad_weighted','mean',n,n,x.sum(axis=0),1


def measure(chrom,groups,mode):
    start=monotonic()
    records=[]
    grams=[]
    means=[]
    pos,values=grid(chrom,mode)
    for name,q in groups:
        t=q[q.chrom.eq(chrom)]
        if t.empty:continue
        spans=['body'] if 'ncg' in t else ['core','flank']
        for zone in spans:
            r,k,n=positions(pos,t,zone)
            if not len(k): continue
            x=values[k]
            def store(series,metric,nrow,nsite,value,nchildren=None):
                kind='mean' if metric=='mean' else 'gram'
                collect=means if kind=='mean' else grams
                assert np.isfinite(value).all() and (value>=-1.e-6).all()
                if kind=='gram':np.testing.assert_allclose(value,value.T,atol=1.e-6,rtol=1.e-9)
                records.append(dict(panel=name,window=zone,series=series,metric=metric,chrom=chrom,
                                    n_input=len(t),n=nrow,n_site=nsite,n_sub=nchildren or nrow,
                                    kind=kind,offset=len(collect)))
                collect.append(value)
            for item in locus_moments(x,r,n):store(*item)
            if name=='grid':
                for item in nested(pos[k],x):store(*item)
    rec=pd.DataFrame(records)
    path=TMP/mode/f'{chrom}.npz'
    np.savez_compressed(path,gram=np.stack(grams),mean=np.stack(means))
    rec['digest']=hash_file(path)
    print(chrom,'seconds',round(monotonic()-start,2),'dyads',len(values),'rows',len(rec),flush=True)
    return rec


def main():
    p=ArgumentParser()
    p.add_argument('--chroms',nargs='+',default=AUTO,choices=AUTO)
    p.add_argument('--mode',default='fractions',choices=['fractions'])
    args=p.parse_args()
    assert len(set(args.chroms))==len(args.chroms)
    (TMP/args.mode).mkdir(exist_ok=True,parents=True)
    groups=list(panels())
    assert len(dict(groups))==len(groups)
    for name,x in groups:
        print(name,len(x))
    files=pd.concat([measure(chrom,groups,args.mode) for chrom in args.chroms],ignore_index=True)
    label=args.mode+('_test' if args.chroms!=AUTO else '')
    write(files,TAB/f'{label}_matrix.tsv.gz')


if __name__=='__main__':main()
