# investigations/contacts/code/trans_contacts.py
"""Measure observed/expected trans contacts to A and B with disjoint sample checks."""
from common import *
from raw_maps import chromsizes
from development import F4I
import h5py, argparse

MS=COOL/'cooltools/mark_saddle'
DEV=MS/'dev_comparison'
N=len(AUTOS)
R=100000
OUTPUT=CACHE/'trans'
OUTPUT.mkdir(exist_ok=True)
KEY=['chrom','b100']
def rep_file(age,s):
    return DEV/'data/replicate_validation/coolers/100kb'/age/f'{s}.100kb.cool'
def merged_file(cond):
    return MS/'adult/data/coolers'/f'{cond}_100kb.cool'

def bins_for(f):
    assert f.attrs['bin-size']==R and f.attrs['storage-mode']=='symmetric-upper'
    names=f['chroms/name'].asstr()[:]
    lens=f['chroms/length'][:]
    for c,n in chromsizes().items(): assert n==lens[list(names).index(c)]
    ids=f['bins/chrom'][:]
    w=f['bins/weight'][:]
    assert f['bins/weight'].attrs['converged'] and not f['bins/weight'].attrs['divisive_weights']
    if 'KR' in f['bins']: np.testing.assert_equal(w,f['bins/KR'][:])
    d=pd.DataFrame({'chrom':names[ids],'start':f['bins/start'][:],'end':f['bins/end'][:],'weight':w})
    assert (d.start%R==0).all()
    d['b100']=d.start//R
    assert not d[KEY].duplicated().any()
    return d

def partners():
    # Fixed masks and fixed trans reference sets across all 12 libraries.
    tot=pd.read_csv(OUT/'map_depth.tsv',sep='\t').set_index(['age','sample'])
    common=None
    for age in AGES:
        for s in SAMPLES:
            with h5py.File(rep_file(age,s),'r') as f:
                d=bins_for(f)
                assert f.attrs['sum']==tot.loc[(age,s),'total']
            if common is None: common=d[KEY].copy()
            assert common[KEY].equals(d[KEY])
            median=d.loc[d.chrom.isin(AUTOS),'weight'].median()
            common[f'{age}_{s}']=d.weight.between(median*.2,median*5.)
    valid=common.iloc[:,2:].all(axis=1)&clear(d)&d.chrom.isin(AUTOS)
    # Use strongly positive or negative 100 kb bins in both age groups. A separate
    # check derives age-independent membership from an orthogonal K27ac annotation.
    pc=pd.read_parquet(CACHE/'pc1_bins.parquet')
    groups=pc.groupby(KEY)
    p=groups.agg(early_ctrl=('P13_ctrl','mean'),early_mut=('P13_mut','mean'),
             adult_ctrl=('adult_ctrl','mean'),adult_mut=('adult_mut','mean'),
             early_ac=('P13_ac_bp','sum'),adult_ac=('adult_ac_bp','sum'),n=('start','size')).reset_index()
    ref=d.loc[valid,KEY].merge(p,on=KEY,how='inner',validate='one_to_one')
    ref=ref.loc[ref.n>=3].copy()
    e=(ref.early_ctrl+ref.early_mut)/2
    a=(ref.adult_ctrl+ref.adult_mut)/2
    ref['A']=(e>.25)&(a>.25)
    ref['B']=(e<-.25)&(a<-.25)
    ref['active']=(ref.early_ac>0)&(ref.adult_ac>0)
    ref['depleted']=(ref.early_ac==0)&(ref.adult_ac==0)
    print('common usable 100 kb bins',len(ref),ref[['A','B','active','depleted']].sum().to_dict())
    return ref

def score_matrix(path,ref,original):
    with h5py.File(path,'r') as f:
        bins=bins_for(f)
        n=len(bins)
        code=pd.Categorical(bins.chrom,categories=AUTOS,ordered=True).codes.astype(np.int32)
        r=bins.merge(ref,on=KEY,how='left',validate='one_to_one',indicator=True)
        assert r[KEY].equals(bins[KEY])
        good=np.isfinite(r.weight)&(code>=0)
        if not original: good&=r._merge.eq('both')
        good=good.to_numpy()
        w=r.weight.to_numpy()
        targets={'all':good}
        for k in (['A'] if original else ['A','B','active','depleted']):
            targets[k]=r[k].eq(True).to_numpy()&good
        counts={k:np.bincount(code[y],minlength=N) for k,y in targets.items()}
        assert all(np.min(v)>0 for v in counts.values())
        schemes=['balanced'] if original else ['balanced','raw']
        mats={(scheme,k):np.zeros(n*N,dtype=float) for scheme in schemes for k in targets}
        h=f['pixels']
        for lo in range(0,f.attrs['nnz'],2_500_000):
            sl=slice(lo,lo+2_500_000)
            a=h['bin1_id'][sl].astype(np.int32)
            b=h['bin2_id'][sl].astype(np.int32)
            goodpair=good[a]&good[b]&(code[a]!=code[b])
            a,b,x=a[goodpair],b[goodpair],h['count'][sl][goodpair]
            y=x*w[a]*w[b]
            for i,j in [(a,b),(b,a)]:
                loc=i*N+code[j]
                for k,targ in targets.items():
                    keep=targ[j]
                    tab=loc[keep]
                    for scheme in schemes:
                        v=(y if scheme=='balanced' else x)[keep]
                        mats[scheme,k]+=np.bincount(tab,weights=v,minlength=n*N)
    # Exposure is the average over all valid pixels of this chromosome pair.
    # Zeroes are implicit in the sparse file and included through the denominator.
    result=bins.loc[good,KEY].copy()
    for scheme in schemes:
        total=mats[scheme,'all'].reshape(n,N)
        sums=np.vstack([total[code==i].sum(axis=0) for i in range(N)])
        np.testing.assert_allclose(sums,sums.T,rtol=1e-8,atol=1.e-6)
        exp=sums/np.outer(counts['all'],counts['all'])
        np.fill_diagonal(exp,1.)
        assert np.min(exp)>0
        for k in targets:
            a=mats[scheme,k].reshape(n,N)[good]
            e=exp[code[good]]
            oe=(a/e/counts[k]).sum(axis=1)/(N-1)
            if k=='all':
                np.testing.assert_allclose(np.mean(oe),1.,rtol=1e-7)
            result[f'{scheme}_{k}']=oe
        if not original:
            for left,right in [('A','B'),('active','depleted')]:
                a=result[f'{scheme}_{left}']; b=result[f'{scheme}_{right}']
                assert a.min()>0 and b.min()>0
                result[f'{scheme}_{left}over{right}']=np.log2(a/b)
    return result

def validate_original():
    pc=homer('adult')
    ref=pc.assign(b100=pc.start//R).groupby(KEY).ctrl.mean().gt(0).rename('A').reset_index()
    orig=pd.read_csv(F4I)
    diagnostics=[]
    for g,col in [('ctrl','transA_WT'),('mut','transA_KO')]:
        z=score_matrix(merged_file(g),ref,True)
        v=orig.merge(z,on=KEY,how='left',validate='one_to_one')
        err=(v.balanced_A-v[col]).abs()
        print('original trans',g,len(v),err.notna().sum(),err.max(),v.balanced_A.corr(v[col]))
        diagnostics.append([g,len(v),err.notna().sum(),err.max(),err.mean(),v.balanced_A.corr(v[col])])
    check=pd.DataFrame(diagnostics,columns=['group','loci','n_match','max_abs_error','mean_abs_error','r'])
    tsv(check,'trans_original_reproduction.tsv')
    assert check.max_abs_error.max()<1.e-7 and check.n_match.min()==len(orig)

def main():
    info()
    parser=argparse.ArgumentParser()
    parser.add_argument('stage',choices=['reproduce','replicates'])
    args=parser.parse_args()
    if args.stage=='reproduce':
        validate_original()
        return
    ref=partners()
    tsv(ref,'trans_reference.tsv.gz')
    paths=[merged_file(g) for g in ['ctrl','mut']]+[DEV/'scripts/coarsen_balance_reps.py']
    wide=ref[KEY].copy()
    for age in AGES:
        for s in SAMPLES:
            src=rep_file(age,s)
            paths.append(src)
            z=score_matrix(src,ref,False)
            print(age,s,len(z),z['balanced_AoverB'].quantile([.01,.5,.99]).to_numpy())
            assert len(z)==len(ref)
            z.to_parquet(OUTPUT/f'{age}_{s}.parquet',index=False)
            wide=wide.merge(z.rename(columns={k:age+'_'+s+'_'+k for k in z if k not in KEY}),
                            on=KEY,validate='one_to_one')
    assert len(wide)==len(ref)
    wide.to_parquet(OUTPUT/'replicates.parquet',index=False)
    file_index(paths,'trans_files.tsv')
if __name__=='__main__': main()
