# investigations/dyads/heldout.py
"""Order CpGs by one adult batch, compare the same sites in the other without shared evidence."""
from contrasts import *
from time import monotonic
from itertools import product

PANELS=['genes','P20_Q1','P20_Q5','grid','atac_gain','atac_loss','atac_other','ring_gain','ub_gain',
        'ub_loss','ub_other','ac_gain','ac_loss','frank_Early','frank_Late','frank_Both']
BINS=[0,10,25,50,75,90,100.11]


def tail_difference(group,y,n,fraction=.25):
    """Top vs bottom fraction of each region. Allocate positions within ties symmetrically."""
    assert group.min()==0 and group.max()==len(n)-1 and n.min()>=4
    order=np.lexsort((y,group))
    a=y[order]
    z=group[order]
    starts=np.r_[0,np.flatnonzero((np.diff(z)!=0)|(np.diff(a)!=0))+1]
    length=np.diff(np.r_[starts,len(a)])
    offset=starts-(np.cumsum(n)-n)[z[starts]]
    width=n[z[starts]]
    take=width*fraction
    lo=np.clip(take-offset,0,length)/take
    hi=np.clip(take+offset+length-width,0,length)/take
    assert np.allclose(np.bincount(z[starts],weights=lo),1.)
    assert np.allclose(np.bincount(z[starts],weights=hi),1.)
    w=np.empty(len(a))
    w[order]=np.repeat((hi-lo)/length,length)
    return w


def simple(y):
    # Slow independent order-statistic calculation to check the tie handling.
    m=len(y)
    v=np.stack([y<k for k in y]).sum(axis=1)
    u=np.stack([y>k for k in y]).sum(axis=1)
    t=m/4
    return (np.maximum(np.minimum(t-u,m-u-v),0)-np.maximum(np.minimum(t-v,m-u-v),0))/(t*(m-u-v))


def check():
    rng=np.random.default_rng(115)
    for maxval in [1,2,3,10,1000]:
        n=rng.integers(4,80,300)
        group=np.repeat(np.arange(len(n)),n)
        y=rng.integers(0,maxval,size=len(group))
        d=tail_difference(group,y,n)
        c=np.concatenate([simple(z) for z in np.split(y,np.cumsum(n)[:-1])])
        np.testing.assert_allclose(c,d,atol=1e-10)
    print('independent rank checks passed',flush=True)


def run_region(chrom,name,zone,t,r,k,n,v):
    take=n>=4
    use=take[r]
    ii=(np.cumsum(take)-1)[r[use]]
    x=v[k[use]].reshape(-1,4,2)  # single-pair adult differences
    count=n[take]
    if len(count)==0:return
    split=np.stack([x[:,::2].mean(axis=1),x[:,1::2].mean(axis=1)],axis=1)
    assert len(ii)==len(x)
    ids=(t.gene_id.to_numpy()[take] if 'gene_id' in t else
        t.start.to_numpy()[take] if name=='grid' else t.center.to_numpy()[take])
    for j in [0,1]:
        for sort_idx,mark in enumerate(['M','H']):
            w=tail_difference(ii,np.rint(split[:,j,sort_idx]*20),count)
            rec=dict(chrom=chrom,panel=name,window=zone,key=ids,n=count,train_batch=j+1,sort=mark)
            train=np.bincount(ii,weights=w*split[:,j,sort_idx])
            assert train.min()>-1e-7
            rec['train']=train
            for h,label in enumerate(['M','H']):
                rec['within_'+label]=np.bincount(ii,weights=w*split[:,j,h])
                rec[label]=np.bincount(ii,weights=w*split[:,1-j,h])
                # Preserve both independent adult comparisons in the test batch.
                for l,sex in zip([1-j,3-j],['F','M']):
                    rec[label+'_'+sex]=np.bincount(ii,weights=w*x[:,l,h])
                assert np.allclose(rec[label],(rec[label+'_F']+rec[label+'_M'])/2,atol=1.e-8)
            assert np.allclose(rec['within_'+mark],rec['train'])
            yield pd.DataFrame(rec)


def baseline(chrom,name,zone,n,r,k,s,v):
    # Within each batch one female and one male control. One pool defines
    # the baseline bin and the other (with its same-sex mutant) the contrast.
    # Use original equal-locus weights before stratifying.
    weights=1./n[r]
    for first,second in product([0,2],[1,3]):
        j=2-first
        h=4-second
        assert len({first,second,j,h})==4 and j%2==0 and h%2==1
        base=.5*(s[k,j]+s[k,h])
        a=np.searchsorted(BINS[1:],base,side='right')
        assert (a<len(BINS)-1).all() and base.min()>=0
        mat=v[k]
        m1,b1=mat[:,first].T
        m2,b2=mat[:,second].T
        u,b=(m1+m2)*.5,(b1+b2)*.5
        f=dict(length=np.ones(len(k)),base=base,M=u,H=b,S=u+b,M2=m1*m2,H2=b1*b2,
               MH=(m1*b2+b1*m2)*.5,S2=(m1+b1)*(m2+b2))
        for weighting,w in [('locus',weights),('dyad',np.ones(len(k)))]:
            rows={key:np.bincount(a,weights=val*w,minlength=len(BINS)-1) for key,val in f.items()}
            rows['n']=np.bincount(a,minlength=len(BINS)-1)
            yield pd.DataFrame(dict(chrom=chrom,panel=name,window=zone,weighting=weighting,pair1=first,
                             pair2=second,low=BINS[:-1],high=BINS[1:],**rows))


def chromosome(chrom,groups):
    start=monotonic()
    pos,x=grid(chrom,'fractions')
    a=x[:,16:].reshape(-1,8,2)
    v=a[:,4:]-a[:,:4]
    s=np.round(a[:,:4].sum(axis=2),4)
    records=[]
    bins=[]
    for name,t in groups:
        if name not in PANELS:continue
        p=t[t.chrom.eq(chrom)]
        if p.empty:continue
        for zone in (['body'] if 'ncg' in t else ['core','flank']):
            r,k,n=positions(pos,p,zone)
            records.extend(list(run_region(chrom,name,zone,p,r,k,n,v)))
            bins.extend(list(baseline(chrom,name,zone,n,r,k,s,v)))
    f=TMP/f'{chrom}_heldout.parquet'
    d=pd.concat(records,ignore_index=True)
    d['key']=d.key.astype(str)
    d.to_parquet(f,index=False,compression='zstd')
    print(chrom,'records',len(d),'seconds',round(monotonic()-start,2),flush=True)
    return dict(chrom=chrom,sha256=hash_file(f),n=len(d)),pd.concat(bins,ignore_index=True)


def summary(files):
    sets=['panel','window','train_batch','sort']
    by_chr=[]
    for row in files.itertuples():
        f=TMP/f'{row.chrom}_heldout.parquet'
        assert hash_file(f)==row.sha256
        y=pd.read_parquet(f,use_threads=False)
        assert len(y)==row.n
        y['S']=y.M+y.H
        y['sites']=y.n
        y['n']=1
        y['posM']=y.M.gt(1.e-8)
        y['negM']=y.M.lt(-1.e-8)
        y['posH']=y.H.gt(1.e-8)
        y['negH']=y.H.lt(-1.e-8)
        y['tied']=y.train.lt(1.e-8)
        by_chr.append(y.groupby(sets+['chrom']).sum(numeric_only=True).reset_index())
    d=pd.concat(by_chr,ignore_index=True)
    write(d,TAB/'rank_by_chr.tsv.gz',float_format='%.11g')
    output=[]
    for order,u in d.groupby(sets):
        row=dict(zip(sets,order))
        t=u.set_index('chrom').loc[AUTO]
        n=omit(t.n.to_numpy())
        for k in ['n','sites','posM','negM','posH','negH','tied']:
            row[k]=t[k].sum()
        for k in ['train','M','H','S','M_F','M_M','H_F','H_M','within_M','within_H']:
            row.update({k if a=='value' else k+'_'+a:b for a,b in interval(omit(t[k].to_numpy())/n).items()})
        output.append(row)
    x=pd.DataFrame(output)
    write(x,TAB/'rank_summary.tsv',float_format='%.10g')
    print(x.query("sort=='M' and panel in ['grid','genes','atac_loss','ub_gain','frank_Late','ring_gain']")[
          sets+['n','sites','train','M','H','H_lo','H_hi','within_H','H_F','H_M','posH','negH']].round(3).to_string(index=False))


def base_summary(b):
    rows=[]
    g=['panel','window','weighting','low','high']
    for order,t in b.groupby(g):
        a=dict(zip(g,order))
        c=t.groupby('chrom').sum(numeric_only=True).loc[AUTO]
        n=omit(c.length.to_numpy())
        assert n.min()>0
        a.update(occurrences=c.n.sum(),weight=n[0]/4)
        for k in ['base','M','H','S','M2','H2','MH','S2']:
            prim=interval(omit(c[k].to_numpy())/n)
            pair=t.groupby(['pair1','pair2'])[[k,'length']].sum()
            results=pair[k]/pair.length
            a.update({k if u=='value' else k+'_'+u:v for u,v in prim.items()})
            a.update({k+'_min_pair':results.min(),k+'_max_pair':results.max()})
        rows.append(a)
    out=pd.DataFrame(rows)
    np.testing.assert_allclose(out.M2+out.H2+2*out.MH,out.S2,atol=1.e-6)
    write(out,TAB/'baseline_summary.tsv',float_format='%.10g')


def main():
    check()
    p=ArgumentParser()
    p.add_argument('--summary',action='store_true')
    arg=p.parse_args()
    if not arg.summary:
        groups=list(panels())
        chunks=[chromosome(chrom,groups) for chrom in AUTO]
        files=pd.DataFrame([x[0] for x in chunks])
        b=pd.concat([x[1] for x in chunks],ignore_index=True)
        write(files,TAB/'rank_inputs.tsv')
        write(b,TAB/'baseline_by_chr.tsv.gz',float_format='%.13g')
    files=read(TAB/'rank_inputs.tsv')
    summary(files)
    base_summary(read(TAB/'baseline_by_chr.tsv.gz'))


if __name__=='__main__':main()
