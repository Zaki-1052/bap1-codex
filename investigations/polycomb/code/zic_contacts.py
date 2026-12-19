# investigations/polycomb/code/zic_contacts.py
"""Locus-first test of P7 GCp promoter contacts in P13 and adult Math1 cerebellar Hi-C."""
import h5py
import importlib.metadata as versions
import pyarrow as pa
pa.set_cpu_count(1)
pa.set_io_thread_count(1)
from itertools import combinations
from helpers import *

D=W/'retained/contacts'
CRES=R/'investigations/contacts/results'
AGES=['P13','adult']
SAMPLES=[f'{a}_M{i}' for a in ['ctrl','mut'] for i in range(1,4)]
REG='chr9'
RES=5000
TSS=np.array([91362412,91365809])
METHODS=['raw','vc','ice']
# Both new summit coordinates fall into ONE 5 kb contact bin.
CANDIDATES={'Zic_TSS':TSS//RES,'Gm29478_TSS':np.array([91404473//RES]),
           'summits':np.unique(np.array([91405758,91409943])//RES),
           'Gm28703_TSS':np.array([90828859//RES]),'ABC_90693':np.array([90693310//RES]),
           'PIF_91548':np.array([91548721//RES]),'Gm31409_TSS':np.array([91961117//RES])}
OFFSET=np.array([-15,-10,-5,5,10,15]) # ±25, ±50, ±75 kb
def p7():
    # Combine only at <=1 kb gaps to avoid overweighting clusters with many short fragments.
    d=read(TAB/'zic_riegman.tsv')
    assert (d.bait_Zic1|d.bait_Zic4).all()
    assert not d[['pif_peakA','pif_peakB']].any().any()
    e=d.drop_duplicates(['pif_start','pif_end']).sort_values('pif_start')
    assert (d.groupby(['pif_start','pif_end']).active.nunique()==1).all()
    clusters=(e.pif_start>e.pif_end.shift()+1000).cumsum()
    zones={};rows=[]
    for _,r in e.groupby(clusters):
        l,h=int(r.pif_start.min()),int(r.pif_end.max())
        key=f'P7_{(l+h)//2000}'
        bins=np.unique(np.concatenate([np.arange(a//RES,(b-1)//RES+1) for a,b in zip(r.pif_start,r.pif_end)]))
        dist=abs(bins[:,None]-CANDIDATES['Zic_TSS']).min()*RES
        eligible=(dist>=20000)&(dist<=1000000)
        if eligible:zones[key]=bins
        rows.append([key,l,h,len(r),r.active.sum(),bins.min()*RES,(bins.max()+1)*RES,len(bins),dist,eligible])
    groups=pd.DataFrame(rows,columns=['region','start','end','n_fragments','n_marked','first_bin','last_bin_end','n_bins','min_distance_bp','tested'])
    write(groups,TAB/'zic_regions_p7.tsv')
    print(groups.to_string(index=False))
    return zones

def prepare():
    q=read(TAB/'zic_region_genes.tsv').set_index('name')
    for k in ['Gm29478','Gm28703','Gm31409']:
        assert int(q.loc[k,'tss']//RES)==CANDIDATES[k+'_TSS'].item()
    assert np.array_equal(q.loc[['Zic4','Zic1'],'tss'],TSS)
    assert len(CANDIDATES['summits'])==1
    q=read(TAB/'acquired_peaks.tsv').set_index('landmark')
    assert np.array_equal(q.loc[['ub_1912','ub_2858'],'center'],[91405758,91409943])
    zones=p7()
    regions=CANDIDATES|zones
    primary=[('Zic_TSS',k) for k in zones]
    primary += [('Zic_TSS',k) for k in CANDIDATES if k!='Zic_TSS']
    primary += [('summits','PIF_91548'),('Gm29478_TSS','PIF_91548'),('ABC_90693','Gm28703_TSS')]
    primary += [('Gm29478_TSS',k) for k in zones]
    return regions,primary

def metadata(age,method):
    f=D/f'promoter_contacts/{age}_{method}_weights.parquet'
    x=pd.read_parquet(f,filters=[('chrom','==',REG)],use_threads=False).reset_index(drop=True)
    assert np.array_equal(x.start,np.arange(len(x))*RES)
    exp=read(CRES/f'expected_{age}_{method}.tsv.gz')
    exp=exp[exp.chrom==REG]
    assert set(exp['sample'])==set(SAMPLES)
    return x,exp

def offmap(age,s):
    return np.load(D/f'maps/{age}_{s}_{REG}.npy',mmap_mode='r')

def verify_map(age,s,b,sets):
    # Direct point reads from the original HDF5 source, independent of the shared diagonal cache.
    path=L/'hic/cool'
    raw=path/'adult_reps'/f'{s}.5000.raw.cool' if age=='adult' else path/'P13/reps'/f'{s}_merged.5000.cool'
    assert raw.is_file()
    n=0
    with h5py.File(raw,'r') as f:
        chrom=f['chroms/name'].asstr()[:].tolist().index(REG)
        offset=f['indexes/chrom_offset'][chrom]
        assert f.attrs['bin-size']==RES and f['chroms/length'][chrom]==LENGTHS[REG]
        for a in sorted(np.unique(np.concatenate(list(sets.values())))):
            i=int(offset)+int(a)
            assert f['bins/start'][i]==a*RES
            lo,hi=f['indexes/bin1_offset'][i:i+2]
            targets=f['pixels/bin2_id'][lo:hi]
            val=f['pixels/count'][lo:hi]
            for target in ['Zic_TSS','PIF_91548','summits','Gm31409_TSS']:
                for z in sets[target]:
                    if z<=a:continue
                    ref=val[targets==offset+z].sum()
                    assert ref==b[a,z-a],(age,s,a,z)
                    n+=1
    assert n>30
    print('direct HDF5 check',age,s,n)

def neighborhood(v,add):
    return np.unique(v[:,None]+np.arange(-add,add+1))

def pair_sets(a,b,valid):
    # Same separation at every shifted pixel, retaining different offsets only once.
    u,v=np.meshgrid(a,b,indexing='ij')
    i,j=u.ravel(),v.ravel()
    assert (np.abs(j-i)>=2).all()
    origin=np.c_[i,j]
    core=valid[i]&valid[j]
    shifts=origin[:,None,:]+OFFSET[None,:,None]
    both=valid[shifts].all(axis=2)
    # Require at least 3 of 6 matched controls, and retain the exact same focal pairs.
    keep=core&(both.sum(axis=1)>=3)
    # Additional control holds the promoter fixed and moves only its partner.
    prior=shifts.copy()
    prior[:,:,0]=i[:,None]
    other=valid[prior].all(axis=2)&(np.abs(prior[:,:,1]-i[:,None])>=4)
    other&=~np.isin(prior[:,:,1],b)
    return origin,keep,shifts,both,prior,other

def signal(pix,valid,weight,expected,mat):
    left=np.minimum(pix[...,0],pix[...,1])
    right=np.maximum(pix[...,0],pix[...,1])
    dist=right-left
    assert np.max(dist)<=416
    cnt=mat[left,dist]
    obs=cnt*weight[left]*weight[right]
    ratio=obs/expected[dist]
    return np.where(valid,ratio,np.nan),np.where(valid,cnt,np.nan)

def contrast(y):
    y=np.asarray(y)
    assert y.shape==(6,)
    if not np.isfinite(y).all():return [np.nan]*9
    c,m=y[:3],y[3:]
    d=m.mean()-c.mean()
    vc,vm=c.var(ddof=1)/3,m.var(ddof=1)/3
    sd=np.sqrt(vc+vm)
    opt=0 if sd==0 else st.t.ppf(.975,(vc+vm)**2/(vc**2/2+vm**2/2))*sd
    case=np.array(list(combinations(range(6),3)))
    effect=2*y[case].mean(axis=1)-2*y.mean()
    perm=(np.abs(effect)>=abs(d)-1e-10).mean()
    return [c.mean(),m.mean(),d,d-opt,d+opt,(m[:,None]>c).sum(),(m[:,None]<c).sum(),sd,perm]

def test(contacts):
    rows=[]
    idx=['age','scheme','anchor','partner','flank']
    for keys,r in contacts.groupby(idx,sort=False):
        d=r.set_index('sample').loc[SAMPLES]
        for f in ['oe','log_oe','log_preference','log_fixed_bait']:
            rows.append([*keys,f,d.nvalid.iloc[0],d.npix.iloc[0],d.n_raw.mean(),d.n_raw.min(),*contrast(d[f])])
    cols=idx+['estimand','nvalid','npix','mean_pixels_raw_sum','min_pixels_raw_sum','control','mutant','effect','low','high','gt','lt','se','label_rank']
    res=pd.DataFrame(rows,columns=cols)
    write(res,TAB/'zic_contact_effects.tsv')
    # Compare effects across ages directly. Equal cohort weights, separate variance per genotype and age.
    rows=[]
    for keys,r in contacts.groupby(idx[1:],sort=False):
        for name in ['log_oe','log_preference','log_fixed_bait']:
            panel=np.stack([r[r.age.eq(age)].set_index('sample').loc[SAMPLES,name].to_numpy().reshape(2,3) for age in AGES])
            d=panel.mean(axis=2)
            v=panel.var(axis=2,ddof=1)/3
            e=np.diff(d,axis=1)[:,0]
            delta=e[1]-e[0]
            half=st.t.ppf(.975,v.sum()**2/(v.ravel()**2/2).sum())*np.sqrt(v.sum()) if np.isfinite(v).all() and v.sum()>0 else np.nan
            rows.append([*keys,name,e[0],e[1],delta,delta-half,delta+half])
    write(pd.DataFrame(rows,columns=idx[1:]+['estimand','early','adult','interaction','low','high']),TAB/'zic_contact_interactions.tsv')
    print(res.query("scheme=='ice' and flank==1 and estimand=='log_oe' and anchor=='Zic_TSS'")[['age','partner','nvalid','npix','min_pixels_raw_sum','effect','low','high','gt','lt']].round(3).to_string(index=False))

def run():
    print('versions',[(s,versions.version(s)) for s in ['h5py','numpy','pandas','pyarrow']])
    sets,comparisons=prepare()
    print('primary comparisons',comparisons)
    metas={(age,method):metadata(age,method) for age in AGES for method in METHODS}
    valid=np.logical_and.reduce([x.valid.to_numpy() for x,_ in metas.values()])
    print('valid chr9 bins',valid.sum(),'of',len(valid))
    rows=[]
    tracks=[]
    for age in AGES:
        for sample in SAMPLES:
            raw=offmap(age,sample)
            assert raw.shape==(len(valid),417)
            verify_map(age,sample,raw,sets)
            for scheme in METHODS:
                x,f=metas[age,scheme]
                weight=x[sample+'_weight'].to_numpy()
                expected=f[f['sample']==sample].sort_values('distance_bp')
                assert np.array_equal(expected.distance_bp,np.arange(417)*RES)
                base=expected.expected.to_numpy()
                assert (base>0).all()
                ok=x.valid.to_numpy()
                for d in [7,9,27,107,134,135]:
                    eligible=np.where(ok[:-d]&ok[d:])[0]
                    assert len(eligible)==expected.n_valid.iloc[d]
                    ref=(raw[eligible,d]*weight[eligible]*weight[eligible+d]).mean()
                    np.testing.assert_allclose(base[d],ref,rtol=1e-8)
                for anchor,partner in comparisons:
                    for pad in [0,1]:
                        a=neighborhood(sets[anchor],pad)
                        b=neighborhood(sets[partner],pad)
                        p,good,ctrl,ok,bfixed,okb=pair_sets(a,b,valid)
                        if not good.any():raise RuntimeError((anchor,partner,'no usable bins'))
                        focal,cnt=signal(p,good,weight,base,raw)
                        down,_=signal(ctrl,ok,weight,base,raw)
                        fixed,_=signal(bfixed,okb,weight,base,raw)
                        value=np.mean(focal[good])
                        control=np.nanmean(down[good],axis=1).mean()
                        if not okb[good].any(axis=1).all():raise RuntimeError('no shifted promoter control')
                        matched=np.nanmean(fixed[good],axis=1).mean()
                        rows.append([age,sample,scheme,anchor,partner,pad,len(p),good.sum(),np.nansum(cnt),
                            value,control,matched,np.log2(value) if value>0 else np.nan,
                            np.log2(value/control) if min(value,control)>0 else np.nan,
                            np.log2(value/matched) if min(value,matched)>0 else np.nan])
                if scheme!='ice':continue
                for anchor in ['Zic_TSS','summits']:
                    a=sets[anchor]
                    j=np.arange(90200000//RES,92100000//RES)
                    y=np.meshgrid(a,j,indexing='ij')
                    p=np.stack(y,axis=2)
                    keep=valid[p[:,:,0]]&valid[p[:,:,1]]&(abs(p[:,:,1]-p[:,:,0])>=4)
                    oe,cnt=signal(p,keep,weight,base,raw)
                    v=keep.all(axis=0)
                    tracks.append(pd.DataFrame({'age':age,'sample':sample,'anchor':anchor,'start':j*RES,'n':np.where(v,cnt.sum(axis=0),np.nan),'oe':np.where(v,oe.mean(axis=0),np.nan)}))
    out=pd.DataFrame(rows,columns=['age','sample','scheme','anchor','partner','flank','npix','nvalid','n_raw','oe','bg_oe','fixed_oe','log_oe','log_preference','log_fixed_bait'])
    write(out,TAB/'zic_contact_libraries.tsv.gz')
    write(pd.concat(tracks,ignore_index=True),TAB/'zic_contact_profiles.tsv.gz')
    test(out)
if __name__=='__main__':run()
