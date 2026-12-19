# investigations/polycomb/code/shipman_controls.py
"""Does nucleotide recovery explain the apparent H3K27me3 specificity in depleted cell lines?"""
from shipman_test import *
from shipman_input import DT,TARGET
from scipy.stats import t

FLAGS={'proper':0,'mq3':3,'mq30':30}
EXTERNAL=RET/'matlik'

def counts(frame):
    """Recount sampled pairs independently with a chromosome-wise histogram."""
    out={}
    base=read(TAB/'shipman_read_sources.tsv')
    prior=read(TAB/'shipman_read_quality.tsv')
    for r in base.itertuples(index=False):
        src=PUBLIC/(r.accession+'_pairs.bin')
        note=json.loads((PUBLIC/(r.accession+'_pairs.json')).read_text())
        assert hash_file(src)==note['sha'] and note['all_pairs']==TARGET
        raw=np.fromfile(src,DT)
        assert len(raw)==note['autosomes']
        for flag,mq in FLAGS.items():
            a=raw[raw['mapq']>=mq]
            v=np.zeros(len(frame),dtype=int)
            for chrom,j in frame.groupby('chrom').indices.items():
                frag=a[a['ch']==int(chrom[3:])]
                left=frag['left'].astype(np.int64)
                center=(left+left+frag['span']-1)//2
                g=frame.iloc[j]
                edges=np.r_[g.start.to_numpy(),g.end.iat[-1]]
                assert np.array_equal(edges,np.arange(len(g)+1)*WIDTH)
                v[j]=np.histogram(center[center<edges[-1]],bins=edges)[0]
            if flag!='proper':
                p=prior[prior.accession.eq(r.accession)&prior.definition.eq(flag)].iloc[0]
                assert len(raw)==p.autosomal_pairs and v.sum()==p.full_bins and v[frame.valid].sum()==p.unmasked
            out[flag,r.mark,r.rep]=v
    return {(flag,mark):np.column_stack([out[flag,mark,i] for i in [1,2,3]]) for flag in FLAGS for mark in ['input','H3K36me3']}

def brain(frame):
    inputs=read(TAB/'matlik_tracks.tsv')
    inputs=inputs[inputs.role.eq('input')]
    assert len(inputs)==11
    result={}
    for r in inputs.itertuples(index=False):
        path=EXTERNAL/(r.gsm+'.npz')
        assert hash_file(path)==r.product_sha
        col=[]
        with np.load(path) as src:
            for chrom in AUTO:
                n=LENGTHS[chrom]//10000
                x=src[chrom]
                assert len(x)==(LENGTHS[chrom]+999)//1000
                col.append(x[:n*10].reshape(n,10).mean(axis=1))
        result[r.gsm]=np.concatenate(col)
    y=pd.DataFrame(result)
    assert len(y)==len(frame) and y.notna().all().all()
    return y

def background(x,frame):
    # Use ten 10-kb flanks, excluding the bin itself and any bin outside the masks.
    valid=frame.valid.to_numpy()
    h=np.zeros(x.shape,dtype='f8')
    for chrom,pos in frame.groupby('chrom').indices.items():
        ok=valid[pos]
        y=x[pos].astype("float64")
        ords=np.arange(len(pos));a=np.maximum(0,ords-5);b=np.minimum(len(pos),ords+6)
        v=np.where(ok[:,None],y,0.)
        z=np.vstack([np.zeros((1,y.shape[1])),np.cumsum(v,axis=0,dtype="float64")])
        cnt=np.r_[0,np.cumsum(ok)]
        n=cnt[b]-cnt[a]-ok
        h[pos]=(z[b]-z[a]-v)/np.maximum(n[:,None],1)
        h[pos[n<6]]=np.nan
        for i in [5,len(pos)//2,len(pos)-6]:
            choose=(abs(ords-i)<=5)&(ords!=i)&ok
            assert choose.sum()==n[i]
            if n[i]>=6:np.testing.assert_allclose(h[pos[i]],y[choose].mean(axis=0),atol=1e-7)
    return h

def match(x,sign,other):
    hi=sign>=np.quantile(sign,.9)
    lo=sign<=np.quantile(sign,.1)
    features=pd.DataFrame(dict(chrom=x.chrom,gc=pd.qcut(x.gc,10,labels=False,duplicates='drop'),
                       cpg=pd.qcut(x.n_cpg,5,labels=False,duplicates='drop'),other=pd.qcut(other,5,labels=False,duplicates='drop')))
    assert not x.genic.any() and not (hi&lo).any()
    def fit(use,extra=None):
        z=features.copy()
        if extra is not None:z['external']=extra
        flags=z.groupby(list(z.columns)).ngroup().to_numpy()
        u=use&hi;v=use&lo
        a=np.bincount(flags,weights=u)[flags]
        b=np.bincount(flags,weights=v)[flags]
        common=(a*b)/np.maximum(a+b,1)
        h=(common/np.maximum(a,1))*u
        l=(common/np.maximum(b,1))*v
        if h.sum()<5 or l.sum()<5:raise ValueError('insufficient shared strata')
        h/=h.sum();l/=l.sum()
        assert np.abs(np.bincount(flags,weights=h-l)).max()<1.e-7
        return h,l
    return fit

def summarize(v,jack):
    n=len(jack)
    err=t.ppf(.975,n-1)*np.sqrt(((jack-jack.mean())**2).sum()*(n-1)/n)
    return dict(estimate=v,low=v-err,high=v+err)

def thresholds(test_pair,external):
    # All choices are made using genomic covariates or the two non-test inputs.
    depth=test_pair.sum(axis=1)
    yes=depth>=0
    yield 'original',yes,None
    yield 'positive_input',depth>0,None
    yield 'positive_in_both',(test_pair>0).all(axis=1),None
    yield 'input_counts',yes,np.minimum(depth,8)
    yield 'brain_input',yes,np.asarray(pd.qcut(external,5,labels=False,duplicates='drop'))
    yield 'brain_middle',external>=np.quantile(external,.10),None
    yield 'brain_and_input',external>=np.quantile(external,.10),np.minimum(depth,8)

def run():
    frame=pd.read_parquet(PUBLIC/'regions.parquet',use_threads=False)
    m=read(TAB/'shipman_sources.tsv')
    raw=counts(frame)
    normal=brain(frame)
    cols={f'{condition}_{k}':rows.sort_values('rep').gsm.to_list() for (condition,k),rows in m.groupby(['condition','mark'])}
    sig={key:frame[v].to_numpy(float) for key,v in cols.items()}
    x=frame[frame.valid&frame.intergenic_far].copy().reset_index()
    assert len(x)==66402
    loc=x['index'].to_numpy()
    center={k:v[loc] for k,v in sig.items()}
    for key,v in raw.items():center['_'.join(key)]=v[loc]
    center['unrelated_input']=normal.to_numpy()[loc]
    broad={'unrelated_input':background(normal.to_numpy(),frame)[loc]}
    for key in ['QuiKO_H3K27me3','QuiKO_H3K36me3','Parental_H3K36me3']:
        broad[key]=background(sig[key],frame)[loc]
    for key in ['input','H3K36me3']:broad['mq3_'+key]=background(raw['mq3',key],frame)[loc]
    ok=np.isfinite(np.column_stack(list(broad.values()))).all(axis=1)
    d0=read(TAB/'shipman_input_libraries.tsv.gz')
    checks=[];effects_out=[];observed=[]
    for selector in ['H3K27me3','H3K9me3']:
        alt='H3K27me3' if selector=='H3K9me3' else 'H3K9me3'
        other=center['QuiKO_'+alt].mean(axis=1)
        for idx in range(2):
            sign=center['QuiKO_'+selector][:,idx]
            select=match(x,sign,other)
            h0,l0=weight_extremes(x,sign,other,'adjusted')
            h,l=select(np.ones(len(x),bool))
            np.testing.assert_allclose(h,h0);np.testing.assert_allclose(l,l0)
            key=dict(selector=selector,rep=idx+1)
            # Verify the raw count ratios against every original input and IP contrast.
            q=d0[d0.region.eq('intergenic')&d0.selector.eq(selector)&d0.rep.eq(idx+1)&d0.match.eq('adjusted')]
            for assay in ['mq3_input','mq3_H3K36me3','mq30_input','mq30_H3K36me3']:
                v=center[assay]
                high=h@v;low=l@v
                orig=q[q.assay.eq(assay)].sort_values('library')
                np.testing.assert_allclose(high,orig.high);np.testing.assert_allclose(low,orig.low)
            # Local and neighboring ratios on precisely the same set.
            nh,nl=select(ok)
            for assay in broad:
                vc=effects(x,(nh,nl),center[assay])
                vf=effects(x,(nh,nl),np.nan_to_num(broad[assay]))
                for j in range(len(vc[2])):
                    observed.append(dict(**key,assay=assay,number=j+1,n_high=(nh>0).sum(),n_low=(nl>0).sum(),
                              center=vc[2][j],neighbor=vf[2][j],delta=vc[2][j]-vf[2][j]))
            # Additional matching uses the mean of the 11 independently sourced brain input profiles.
            y=center['unrelated_input']
            visibility=(y/np.median(y,axis=0)).mean(axis=1)
            for flag in FLAGS:
                inp=center[flag+'_input'];ip=center[flag+'_H3K36me3']
                groups={}
                for leave in range(3):
                    for method,eligible,extra in thresholds(np.delete(inp,leave,axis=1),visibility):
                        a,b=select(eligible,extra)
                        vals={};jk={}
                        for assay,v in [('input',inp[:,[leave]]),('IP',ip),('unrelated',y),('full',center['QuiKO_H3K36me3']),
                                       ('check',center['QuiKO_'+selector][:,[1-idx]])]:
                            _,_,e,j=effects(x,(a,b),v)
                            vals[assay]=e.mean()
                            jk[assay]=j.mean(axis=1)
                        for name in ['IP','full']:
                            vals[name+'_minus_input']=vals[name]-vals['input']
                            jk[name+'_minus_input']=jk[name]-jk['input']
                        checks.append(dict(**key,method=method,filter=flag,held_input=leave+1,n_high=(a>0).sum(),
                           n_low=(b>0).sum(),ess_high=1/(a@a),ess_low=1/(b@b),**vals))
                        for assay,v in vals.items():
                            groups.setdefault((method,assay),[]).append((v,jk[assay]))
                for (method,assay),collection in groups.items():
                    assert len(collection)==3
                    values,deletes=zip(*collection)
                    details=summarize(np.mean(values),np.mean(deletes,axis=0))
                    effects_out.append(dict(**key,method=method,filter=flag,assay=assay,
                                         min_held=min(values),max_held=max(values),**details))
    a=pd.DataFrame(checks);b=pd.DataFrame(effects_out);z=pd.DataFrame(observed)
    write(a,TAB/'shipman_recovery_groups.tsv')
    write(b,TAB/'shipman_recovery_effects.tsv')
    write(z,TAB/'shipman_recovery_flanks.tsv')
    print(z[z.selector.eq('H3K27me3')].groupby(['rep','assay'])[['center','neighbor','delta']].mean().round(4))
    print(b[b.selector.eq('H3K27me3')&b['filter'].eq('mq3')&b.assay.isin(['input','unrelated','IP_minus_input'])].round(4).to_string(index=False))
if __name__=='__main__':run()
