# reviews/final/coordinates/paired.py
"""Control for different widths and coverage in comparisons of §102-style DNA tests.

Control both endpoint and anchor changes by repeating both measurements at
the same locations and dyads. The H2AK119ub status is defined once, either
from the P12 or adult experiment. The units of inference are pools or
genomic blocks. Never treat four assignments as four new experiments.
"""
from common import *
from scipy.stats import t
from itertools import product

HERE=Path(__file__).resolve().parent
EARLY=L/'workdir/DPA/early/250823_Bap1_early_K119ub'
KEY=['chrom','start','end']
MARKS=['mc','hmc','modc']
D=R/'investigations/acquisition/results'
SITES=read(D/'tiles.tsv').set_index('chrom')
MD=read(D/'libraries.tsv')
assert (MD.stage==['P12']*8+['adult']*8).all()
assert (MD.condition==(['control']*4+['mutant']*4)*2).all()
assert (MD.sex==['female','female','male','male']*4).all()


def groups(age):
    source=EARLY/'250823_Bap1_early_K119ub_diffbind_results_ap.txt' if age=='P12' else M/'peaks/diffbind/K119ub_diffbind_results_summit_appended_ap.txt'
    p=read(source)
    p=p[p.Peak_Chr.isin(AUTO)].copy()
    p['source_idx']=p.index
    p['group']=np.select([(p.FDR<.05)&(p.Fold>0),(p.FDR<.05)&(p.Fold<0)],['gain','loss'],default='other')
    p['chrom']=p.Peak_Chr
    p['start']=p.Peak_Start-1
    p['end']=p.Peak_End
    p['a']=p.Summit_Start-1
    p['b']=p.Summit_End
    p['unique']=~p.duplicated(['Summit_Chr','a','b'],keep=False)
    p['center']=np.floor((p.a+p.b)/2)
    p['center_inside']=(p.Summit_Chr==p.Peak_Chr)&p.center.ge(p.start)&p.center.lt(p.end)
    p['accepted']=p['unique']&p.center_inside&(p.b-p.a==401)
    for mask in blacklists().values():
        p.loc[overlap_mask(p,mask),'accepted']=False
        p.loc[overlap_mask(p[['chrom','a','b']].set_axis(KEY,axis=1),mask),'accepted']=False
    z=p[p.accepted].copy()
    print(age,len(p),'autosomal full peaks',p.a.isna().sum(),'missing summits',
          ((~p.center_inside)&p.a.notna()).sum(),'assigned center outside',
          ((~p['unique'])&p.a.notna()).sum(),'using shared summits',len(z),'retained',flush=True)
    for f in ['a','b','center']:z[f]=z[f].astype(int)
    assert not z.duplicated(KEY).any() and z.FDR.notna().all()
    assert (z.width==z.end-z.start).all() and (z.b-z.a==401).all()
    return z[['source_idx',*KEY,'a','b','center','group','width','FDR','Fold']].assign(selection=age)


def sites(c):
    p=W/'retained/cg'/f'{c}.npz'
    assert hash_file(p)==SITES.at[c,'grid']
    with np.load(p) as data:
        positions=data['pos']
        assert list(data['sample_id'])==MD.sample_id.tolist()
    arrays=[]
    for stage in ['P12','adult']:
        f=W/'retained/quant'/stage/f'{c}.npz'
        assert hash_file(f)==SITES.at[c,stage.lower()]
        with np.load(f) as fh:
            assert list(fh['sample_id'])==MD[MD.stage==stage].sample_id.tolist()
            assert list(fh['fields'])[:4]==['num_mC','num_hmC','num_modC','num_C']
            arrays.append(fh['raw'][:,:,:4])
    a=np.concatenate(arrays,axis=1).astype('i4')
    n=a[:,:,2]+a[:,:,3]
    assert np.all(a[:,:,:2].sum(2)<=a[:,:,2])
    ok=(n.min(1)>0)&(n[:,:8].mean(1)>=10)&(n[:,8:].mean(1)>=10)
    # One vote per matched dyad. Both ages retain identical genomic support.
    profiles=100.*a[ok,:,:3]/n[ok,:,None]
    return positions[ok],profiles


def calculate(x):
    rows=[]
    for chrom in AUTO:
        a=x[x.chrom==chrom]
        pos,y=sites(chrom)
        cum=np.zeros((len(pos)+1,16,3))
        np.cumsum(y,axis=0,out=cum[1:])
        data={}
        keep=np.ones(len(a),bool)
        for name,start,end in [('full',a.start,a.end),('summit',a.a,a.b)]:
            l=pos.searchsorted(start.to_numpy())
            r=pos.searchsorted(end.to_numpy())
            data[name+'_n']=r-l
            keep&=r>l
            levels=(cum[r]-cum[l])/np.maximum(1,(r-l))[:,None,None]
            for j,idx in enumerate(np.linspace(0,len(a)-1,5,dtype=int)):
                m=(pos>=start.iloc[idx])&(pos<end.iloc[idx])
                assert m.sum()==r[idx]-l[idx]
                if m.any():np.testing.assert_allclose(y[m].mean(0),levels[idx],atol=2e-7)
            for j,k in enumerate(MARKS):
                for i in range(16):data[f'{name}_{k}_{i}']=levels[:,i,j]
        h=pd.concat([a,pd.DataFrame(data,index=a.index)],axis=1)
        h['covered']=keep
        rows.append(h)
        print(chrom,len(pos),keep.sum(),len(a),flush=True)
    return pd.concat(rows,ignore_index=True)


def estimate(q):
    out=[];sizes=[]
    for (age,group),sub in q.groupby(['selection','group']):
        sizes.append(dict(selection=age,group=group,eligible=len(sub),n=sub.covered.sum(),
             width_median=sub.width.median(),n_central=sub.summit_n.gt(0).sum(),n_full=sub.full_n.gt(0).sum()))
    for age,mark in product(['P12','adult'],MARKS):
        a=q[(q.selection==age)&q.covered]
        assert not a.duplicated(KEY).any()
        foreach={}
        for band in ['full','summit']:
            raw=a[[f'{band}_{mark}_{i}' for i in range(16)]].to_numpy()
            for group,g in a.groupby('group').indices.items():
                y=raw[g,:]
                chrom=a.chrom.to_numpy()[g]
                assert min(y.shape)>0 and set(chrom)==set(AUTO)
                v=np.array([y[chrom!=c].mean(0) for c in ['all',*AUTO]])
                foreach[band,group]=v[:,[4,5,6,7,12,13,14,15]]-v[:,[0,1,2,3,8,9,10,11]]
        for band in ['full','summit','full_minus_summit']:
            if band=='full_minus_summit':
                for grp in ['gain','loss','other']:
                    foreach[band,grp]=foreach['full',grp]-foreach['summit',grp]
            for key in ['gain','loss']:
                foreach[band,key+'_vs_other']=foreach[band,key]-foreach[band,'other']
            for group in ['gain','loss','other','gain_vs_other','loss_vs_other']:
                z=foreach[band,group]
                u=z[:,:4].mean(1);v=z[:,4:].mean(1)
                se0=z[0,:4].std(ddof=1)/2;se1=z[0,4:].std(ddof=1)/2
                d0=se0**2;d1=se1**2
                df=3*(d0+d1)**2/(d0**2+d1**2)
                for term,series,se,degree in [('P12',u,se0,3),('adult',v,se1,3),('interaction',v-u,np.sqrt(d0+d1),df)]:
                    hw1=t.ppf(.975,degree)*se
                    hw2=t.ppf(.975,18)*np.sqrt(18)*series[1:].std()
                    out.append(dict(selection=age,mark=mark,geometry=band,group=group,term=term,
                           value=series[0],pool_low=series[0]-hw1,pool_high=series[0]+hw1,
                           genome_low=series[0]-hw2,genome_high=series[0]+hw2,
                           **dict(zip(['P12_F1','P12_F2','P12_M1','P12_M2','F1','F2','M1','M2'],z[0],strict=True))))
    return pd.DataFrame(out),pd.DataFrame(sizes)


if __name__=='__main__':
    merged=pd.concat([groups(a) for a in ['adult','P12']],ignore_index=True)
    values=calculate(merged)
    # Keep all locations and counts for a direct trace of the eligibility choice.
    raw=HERE/'age_comparison.parquet'
    values.to_parquet(raw,index=False,compression='zstd')
    pd.testing.assert_frame_equal(values,pd.read_parquet(raw,use_threads=False))
    print(raw,hash_file(raw))
    out,support=estimate(values)
    print(support.to_string(index=False))
    write(out,HERE/'same_peak.tsv',float_format='%.10g')
    write(support,HERE/'same_peak_support.tsv')
    print(out.query("group=='gain_vs_other' and term=='interaction'").iloc[:,:10].round(3).to_string(index=False))
