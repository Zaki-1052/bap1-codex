# reviews/synthesis_partner_check/code/independent.py
"""Reconstruct valid contact pairs, gene membership and 3 x 3 OE matrices from the six Coolers."""
from common import *
from scipy.ndimage import uniform_filter1d
import h5py
import sys
import bioframe as bf

def cooldown(name):
    stage,code=name.split('_',1)
    return L/('P13/reps/'+code+'_merged.5000.cool' if stage=='P13' else 'adult_reps/'+code+'.5000.raw.cool')

def masks():
    frames=[table(DC/'mask.tsv.gz')]
    for file in ['250123blacklist.bed','mm10-blacklist.v2.bed','cre_artifact_blacklist.bed']:
        frames.append(table(REPOS/'mariner_hi-c/tads'/file,usecols=[0,1,2],header=None,names=['chrom','start','end'],comment='#'))
    return bf.merge(pd.concat(frames),min_dist=0)

def names(meta,chrom):
    i=np.flatnonzero(meta['chroms/name'].asstr()[:]==chrom).item()
    a,b=meta['indexes/chrom_offset'][i:i+2]
    assert np.array_equal(meta['bins/start'][a:b],np.arange((b-a))*5000)
    assert meta.attrs['storage-mode']=='symmetric-upper' and meta.attrs['bin-size']==5000
    return a,b

def weights(maps,chrom,mask,weights,depth):
    fields={}
    test=[]
    for lib,h in maps.items():
        a,b=names(h,chrom)
        w=weights[lib][a:b]
        v=depth[lib]
        d=v.loc[v.chrom.eq(chrom)].sort_values('start')
        assert np.array_equal(d.start.to_numpy(),np.arange(b-a)*5000)
        n=d.mid.to_numpy(dtype=float)+d.far.to_numpy(dtype=float)
        m=np.median(n)
        good=np.isfinite(w)&(w>0)&(n>=m*.2)&(n<=4*m)
        fields[lib]=w
        test.append(good)
    idx=np.arange(len(w))
    use=pd.DataFrame({'chrom':chrom,'start':idx*5000,'end':(idx+1)*5000})
    valid=bf.count_overlaps(use,mask[mask.chrom==chrom])['count'].to_numpy()==0
    valid&=np.all(test,axis=0)
    safe=np.convolve(valid.astype(int),np.ones(3,dtype=int),mode='same')==3
    return fields,valid,safe

def read_contacts(lib,h,chrom,valid,weight):
    """Read every cis pixel directly into a compact set of diagonals, including implicit zeroes."""
    start,end=names(h,chrom)
    n=end-start
    z=np.zeros((103,n),dtype=np.int32)
    seq=h['indexes/bin1_offset'][start:end+1]
    marginal=np.zeros(n)
    ice=np.zeros(n)
    depth=np.zeros(n)
    for i in range(0,n,4096):
        l,r=seq[i],seq[min(n,i+4096)]
        # Recover bin1 IDs by differencing the Cooler row pointers.
        a=np.repeat(np.arange(i,min(n,i+4096)),np.diff(seq[i:i+4097]))
        b=h['pixels/bin2_id'][l:r]-start
        counts=h['pixels/count'][l:r]
        assert len(a)==len(b) and np.all(counts>0) and (a<=b).all()
        cis=(b<n)&(b-a>=2)
        a,b,counts=a[cis],b[cis],counts[cis]
        near=(b-a<=102)
        z[b[near]-a[near],a[near]]=counts[near]
        for ix in (a,b):
            depth+=np.bincount(ix[b-a>=4],weights=counts[b-a>=4],minlength=n)
        allow=(weight[a]>0)&np.isfinite(weight[a])&(weight[b]>0)&np.isfinite(weight[b])
        a,b,counts=a[allow],b[allow],counts[allow]
        norm=counts/(weight[a]*weight[b])
        for ix in (a,b):
            ice+=np.bincount(ix,weights=norm,minlength=n)
            marginal+=np.bincount(ix,weights=counts,minlength=n)
    assert (depth>=0).all()
    ok=np.isfinite(weight)&(weight>0)
    cvraw=np.std(marginal[ok])/np.mean(marginal[ok])
    cv=np.std(ice[ok])/np.mean(ice[ok])
    assert cv<.01 and cv<cvraw
    # Count all admissible pairs by separation with a binary autocorrelation.
    from scipy.signal import correlate
    den=np.rint(correlate(valid.astype(float),valid.astype(float),method='fft')[n-1:n+102]).astype(int)
    q=np.zeros((2,103,n),dtype=float)
    for delta in range(2,103):
        i=np.where(valid[delta:]&valid[:-delta])[0]
        assert den[delta]==len(i) and len(i)>0
        q[0,delta,i]=z[delta,i].astype(float)/(weight[i]*weight[i+delta])
        q[1,delta,i]=z[delta,i]
    exp=q.sum(axis=2)/den
    assert (exp[:,2:]>0).all()
    q[:,2:]/=exp[:,2:,None]
    return q,den,exp,cvraw,cv,depth

def score(q,central,partner):
    d=abs(central-partner)
    m=np.minimum(central,partner)
    assert d.min()>=4 and d.max()<=100
    # Pixel (row + i, column + j) corresponds to (offset + j - i, row + i).
    # Sum the three neighboring distances first, then move the starting row by one.
    pre=uniform_filter1d(q,size=3,axis=1,mode='constant')
    ans=(pre[:,d+1,m-1]+pre[:,d,m]+pre[:,d-1,m+1])/3
    return np.stack([ans,q[:,d,m]],axis=0)

def projection(chrom,valid,safe,calls,genes,grid,triples):
    n=len(safe)
    keep=genes[genes.chrom==chrom]
    candidate=np.full(n,-1,dtype=int)
    wide=np.zeros(n,dtype=bool)
    for k in keep.itertuples():
        lo=int((k.start+2001*(k.strand=='+')+4999)//5000)
        hi=int((k.end-2001*(k.strand=='-'))//5000)
        if hi<=lo:
            continue
        assert (candidate[lo:hi]==-1).all()
        candidate[lo:hi]=k.row_id
        if hi-lo>=3:
            wide[lo+1:hi-1]=True
    count=np.bincount(calls.pos.to_numpy()//5000,minlength=n)
    den=np.ones(n,bool)
    for j in range(8,16):
        amount=np.bincount(calls.pos.to_numpy()//5000,weights=calls[f'M{j}']+calls[f'H{j}'],minlength=n)
        den&=amount>0
    center=np.where((candidate>=0)&(count>=10)&den&safe)[0]
    use=np.zeros(n,bool)
    use[center]=True
    d=np.arange(4,101)
    g=grid.start.to_numpy()//5000
    assert use[g].all() and np.array_equal(candidate[g],grid.gene)
    assert np.array_equal(wide[g],grid.whole) and np.array_equal(count[g],grid.n)
    # Derive triplets through the outside gene rather than choosing which side is inside.
    other=(center[:,None]+np.r_[-d,d])
    p,k=np.where((other>=0)&(other<n))
    c=center[p]
    o=other[p,k]
    s=2*c-o
    ok=(s>=0)&(s<n)&use[o]&(candidate[o]!=candidate[c])
    c,o,s=c[ok],o[ok],s[ok]
    ok=use[s]&(candidate[s]==candidate[c])
    c,o,s=c[ok],o[ok],s[ok]
    order=np.lexsort((o,c))
    key=triples.sort_values(['center','other'])
    for a,label in [(c,'center'),(s,'same'),(o,'other'),(candidate[c],'focal'),(candidate[o],'partner'),(wide[c]&wide[s]&wide[o],'inside15')]:
        np.testing.assert_array_equal(a[order],key[label])
    np.testing.assert_array_equal(np.unique(np.r_[c,o,s]),g)
    return len(center)

def main():
    genes=table(DC/'genes_chemistry.parquet')
    core=table(R/'results/core/genes.tsv.gz')
    core['intersect_count']=bf.count_overlaps(core[['chrom','start','end']],core[['chrom','start','end']])['count']
    assert (core.intersect_count.eq(1)==~core.overlapping_gene).all()
    genes=genes[genes.clean_v2&genes.isolated].merge(core[['chrom','start','end','gene_id','strand','intersect_count']],
        on=['chrom','start','end','gene_id'],validate='one_to_one')
    assert len(genes)==14391 and genes.intersect_count.eq(1).all()
    mask=masks()
    maps={s:h5py.File(source(cooldown(s)),'r') for s in LIBS}
    weights0={s:np.load(source(W/'retained/contacts/maps'/f'{s}_ice.npy')) for s in LIBS}
    depth={s:table(W/'retained/contacts/maps'/f'{s}_coverage.parquet') for s in LIBS}
    grid=table(CONT/'grid.parquet')
    t=table(CONT/'triples.parquet')
    p=table(CONT/'peak_contacts.parquet').set_index('peak')
    v=table(CONT/'mirrors.parquet')
    seeds=table(MM/'direct_mirror.parquet').set_index('peak')
    mirrors=table(MM/'mirror_pairs.tsv.gz')
    ref=table(CONT/'reference.tsv.gz')
    rows=[];regions=[]
    for chrom in AUTOS:
        w,valid,safe=weights(maps,chrom,mask,weights0,depth)
        x=grid[grid.chrom==chrom]
        tr=t[t.chrom==chrom]
        u=v[v.chrom==chrom]
        calls=table(W/'retained/discordance/genic'/f'{chrom}.parquet')
        n=projection(chrom,valid,safe,calls,genes,x,tr)
        mm=mirrors[mirrors.chrom.eq(chrom)].copy()
        center=(seeds.loc[mm.peak,'center'].values//5000).astype(int)
        select=safe[center].copy()
        for side in ['same','neighbor']:
            alt=mm[side].values//5000
            select&=safe[alt]&(abs(center-alt)>=4)&(abs(center-alt)<=100)
        mm=mm[select]
        mm=mm[mm.peak.isin(mm.peak.value_counts().loc[lambda x:x>=10].index)]
        assert np.array_equal(mm[['peak','same','neighbor']],u[['peak','pos1','pos2']])
        for label,source_label in [('same','pos1'),('other','pos2')]:
            assert np.array_equal(u[label],u[source_label]//5000)
        np.testing.assert_array_equal(u.center,np.floor(seeds.loc[u.peak,'center'].values/5000))
        regions.append(dict(chrom=chrom,valid=valid.sum(),tested=n,seen=len(x),triples=len(tr),genes=tr.focal.nunique(),
                            peaks=u.peak.nunique(),mirrors=len(u)))
        for lib,h in maps.items():
            q,den,ev,cvraw,cv,actual=read_contacts(lib,h,chrom,valid,w[lib])
            a=depth[lib].loc[lambda z:z.chrom.eq(chrom)]
            expected=a.mid+a.far
            np.testing.assert_array_equal(actual,expected)
            src=ref[ref.chrom.eq(chrom)&ref['sample'].eq(lib)].sort_values('lag5')
            np.testing.assert_array_equal(den[2:],src.pairs)
            np.testing.assert_allclose(ev[:,2:],src[['ice_avg','raw_avg']].values.T,rtol=1e-12)
            diff=[];checks=[]
            for kind,d in [('grid',tr),('peak',u)]:
                for arm in ['same','other']:
                    z=score(q,d.center.to_numpy(),d[arm].to_numpy())
                    if kind=='grid':
                        a=tr
                        b=z.reshape((4,-1)).T
                    else:
                        data=pd.DataFrame(z.reshape((4,-1)).T)
                        b=data.groupby(d.peak.to_numpy()).mean()
                        a=p.loc[b.index]
                        b=b.to_numpy()
                    keys=[f'{lib}_{method}_{shape}_{arm}' for shape in ['area','one'] for method in ['ice','raw']]
                    f=a[keys].to_numpy(float)
                    limit=1e-7 if kind=='grid' else 1e-10
                    np.testing.assert_allclose(f,b,rtol=limit,atol=1e-10)
                    diff.append(abs(f-b).max())
                    checks.append(f.size)
            rows.append(dict(chrom=chrom,library=lib,cv_raw=cvraw,cv_ice=cv,individual_values=sum(checks),max_abs=max(diff)))
        print(regions[-1],max(diff),flush=True)
    for h in maps.values():h.close()
    test=pd.DataFrame(regions)
    pd.testing.assert_frame_equal(test.rename(columns={'valid':'contacts'}),table(CONT/'coverage.tsv').drop(columns='bins'),check_dtype=False)
    print('Totals',test.drop(columns='chrom').sum().to_dict(),pd.DataFrame(rows).individual_values.sum(),flush=True)
    write(rows,'contact_check.tsv')
    write(test,'coverage_check.tsv')
    report('contact_check')

if __name__=='__main__':
    main()
