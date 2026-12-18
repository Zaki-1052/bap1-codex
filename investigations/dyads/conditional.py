# investigations/dyads/conditional.py
"""Compare center and flank after standardizing measured control distributions in disjoint libraries."""
from contrasts import *
from time import monotonic

FEATURES=['train_S','train_H','ctrl_S','ctrl_H','ctrl_M','S','H','M','M2','H2','S2','MH','Sgain','Sloss','Hgain','Hloss']
TAGS=['atac_loss','atac_gain','ub_gain','ring_gain','ac_loss','frank_Late','frank_Early']
CHOICES=list(product([0,2],[1,3]))
FOLDER=TMP/'matches'


def prepare():
    FOLDER.mkdir(parents=True,exist_ok=True)
    groups=[(k,t) for k,t in panels() if k in TAGS]
    files=[]
    for j,c in enumerate(AUTO):
        start=monotonic()
        p,y=grid(c,'fractions')
        rates=np.rint(y*10).astype('i2')
        for name,q in groups:
            t=q[q.chrom.eq(c)]
            slots=[positions(p,t,z) for z in ['core','flank']]
            # Require support in both windows for exactly the same set of loci.
            active=(slots[0][2]>0)&(slots[1][2]>0)
            for window,(r,k,n) in zip(['core','flank'],slots):
                ok=active[r]
                z=r[ok]
                ix=k[ok]
                f=FOLDER/f'{name}_{c}_{window}.npz'
                np.savez_compressed(f,region=t.center.to_numpy()[z],dyad=p[ix],weight=1./n[z],rates=rates[ix])
                files.append(dict(panel=name,chrom=c,window=window,n=active.sum(),n_site=ok.sum(),sha256=hash_file(f)))
        print('packed',c,round(monotonic()-start,2),flush=True)
    write(pd.DataFrame(files),TAB/'conditional_inputs.tsv')


def sample(name):
    inputs=read(TAB/'conditional_inputs.tsv')
    blocks=[]
    for row in inputs[inputs.panel.eq(name)].itertuples():
        f=FOLDER/f'{name}_{row.chrom}_{row.window}.npz'
        assert row.sha256==hash_file(f)
        with np.load(f) as d:
            assert len(d['dyad'])==row.n_site and np.isclose(d['weight'].sum(),row.n)
            blocks.append((d['rates'],d['weight'],np.full(row.n_site,AUTO.index(row.chrom),int),
                            np.full(row.n_site,int(row.window=='flank'),int),d['region'],d['dyad']))
    return [np.concatenate(z) for z in zip(*blocks)]


def site_metrics(y,i,j):
    # One sex-by-genotype pair per adult batch held for the evaluation.
    # The other two control libraries are used only to choose the strata.
    test=[i,j]
    train=[2-i,4-j]
    assert len(set(test+train))==4
    z=y[:,16:].reshape(-1,8,2).astype(float)/10
    x=z[:,test]
    b=z[:,np.array(test)+4]
    m,h=(b-x).transpose(2,0,1)
    s=m+h
    wt=x.mean(axis=1)
    base=z[:,train].mean(axis=1)
    raw=np.column_stack([base.sum(axis=1),base[:,1],wt.sum(axis=1),wt[:,1],wt[:,0],
                         s.mean(axis=1),h.mean(axis=1),m.mean(axis=1),m.prod(axis=1),h.prod(axis=1),
                         s.prod(axis=1),.5*(m[:,0]*h[:,1]+m[:,1]*h[:,0])])
    # Use complementary states and cross-batch terms for odds; M and H above are percentage points.
    s0=x.sum(axis=-1)*.01
    s1=b.sum(axis=-1)*.01
    cross=np.column_stack([(s1*(1-s0[:,::-1])).mean(axis=1),(s0*(1-s1[:,::-1])).mean(axis=1),
                           (b[:,:,1]*x[:,::-1,0]).mean(axis=1)*.0001,
                           (x[:,:,1]*b[:,::-1,0]).mean(axis=1)*.0001])
    return np.column_stack([raw,cross])


def categories(y,joint):
    s=np.rint(y[:,0]*20).astype(int)
    h=np.rint(y[:,1]*20).astype(int)
    m=s-h
    if joint=='raw':return np.zeros(len(s),int)
    if joint=='S1':return s//20
    if joint=='S5':return s//100
    if joint=='S2.5':return s//50
    if joint=='MH5':return m//100*21+h//100
    if joint=='MH2.5':return m//50*41+h//50
    if joint=='S2.5_H5':return s//50*21+h//100
    if joint=='S1_H1':return s//20*101+h//20
    raise ValueError(joint)


def matched(index,zone,w,chrom,values,method,minimum=10):
    """Compute one common support distribution and cell-wise mean outcomes in each window."""
    levels=int(index.max()+1)
    k=zone*levels+index
    def sum_by(d):
        return np.bincount(k,weights=d,minlength=2*levels).reshape(2,levels)
    a=sum_by(w)
    n=sum_by(None)
    keep=(n>=minimum).all(axis=0)
    # The overlap distribution downweights both windows where one is sparse.
    if method=='overlap':
        t=a[:,keep]
        mass=(t[0]*t[1])/(t[0]+t[1])
        goal=mass/mass.sum()
    elif method in ['core','flank']:
        t=a[:,keep]
        mass=t[int(method=='flank')]
        goal=mass/mass.sum()
    else:raise ValueError(method)
    assert keep.any()
    multiplier=np.zeros_like(a)
    multiplier[:,keep]=goal/t
    weights=w*multiplier.ravel()[k]
    p=sum_by(weights)
    np.testing.assert_allclose(p[0],p[1],atol=1.e-11)
    np.testing.assert_allclose(p.sum(axis=1),1.,atol=1.e-11)
    # Leave chromosomes out with weights fixed, reporting genomic variation separately from measurement error.
    v=chrom+zone*19
    y=np.column_stack([np.bincount(v,weights=weights*col,minlength=38) for col in values.T]).reshape(2,19,-1)
    size=np.bincount(v,weights=weights,minlength=38).reshape(2,19)
    d=omit(y.transpose(1,0,2))/omit(size.T)[:,:,None]
    f=dict(zip(FEATURES,np.moveaxis(d,2,0)))
    f['log_SU']=np.log2(f['Sgain']/f['Sloss'])
    f['log_HM']=np.log2(f['Hgain']/f['Hloss'])
    np.testing.assert_allclose(f['M']+f['H'],f['S'],atol=1.e-7)
    np.testing.assert_allclose(f['M2']+2*f['MH']+f['H2'],f['S2'],atol=1.e-7)
    out=dict(cells=keep.sum(),available=((n>0).any(axis=0)).sum())
    for c,label in enumerate(['core','flank']):
        out[label+'_occurrences']=n[c].sum()
        out[label+'_in_support']=n[c,keep].sum()
        out[label+'_mass_kept']=a[c,keep].sum()/a[c].sum()
        out[label+'_dyad_ess']=1./np.sum(weights[zone==c]**2)
        out[label+'_max_weight']=weights[zone==c].max()
    return out,f


def summary():
    rows=[]
    estimates=[]
    for name in TAGS:
        y,w,chrom,zone,region,dyad=sample(name)
        print(name,len(y),flush=True)
        for i,j in CHOICES:
            features=site_metrics(y,i,j)
            for rule in ['raw','S5','S2.5','S1','MH5','MH2.5','S2.5_H5','S1_H1']:
                cat=categories(features,rule)
                for method in ['overlap','core','flank'] if rule in ['S1','MH2.5','S2.5_H5'] else ['overlap']:
                    for minimum in ([10,1] if rule in ['MH2.5','S1_H1'] and method=='overlap' else [10]):
                        info=dict(panel=name,rule=rule,distribution=method,minimum=minimum,test_pair=f'{i}_{j}')
                        support,fields=matched(cat,zone,w,chrom,features,method,minimum)
                        rows.append({**info,**support})
                        for k,d in fields.items():
                            t=interval(d[:,0]-d[:,1])
                            estimates.append(dict(**info,metric=k,core=d[0,0],flank=d[0,1],**t))
    write(pd.DataFrame(rows),TAB/'matched_support.tsv.gz',float_format='%.10g')
    x=pd.DataFrame(estimates)
    write(x,TAB/'matched_splits.tsv.gz',float_format='%.10g')
    z=x.groupby(['panel','rule','distribution','minimum','metric']).agg(core=('core','mean'),flank=('flank','mean'),
                      gap=('value','mean'),min_gap=('value','min'),max_gap=('value','max'),
                      smallest_lo=('lo','min'),largest_hi=('hi','max')).reset_index()
    write(z,TAB/'matched_average.tsv',float_format='%.10g')
    p=z.query("distribution=='overlap' and minimum==10 and rule in ['raw','S1','MH2.5','S1_H1'] and panel in ['atac_loss','ub_gain','frank_Late']")
    print(p.pivot(index=['panel','rule'],columns='metric',values='gap')[['train_S','ctrl_S','ctrl_H','M','H','S','MH','log_SU','log_HM']].round(3).to_string())


if __name__=='__main__':
    parser=ArgumentParser()
    parser.add_argument('--use-cache',action='store_true')
    args=parser.parse_args()
    if not args.use_cache:prepare()
    summary()
