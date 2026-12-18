# investigations/masking/compare.py
"""Compare complete DNA sites, visible sites and the same peaks with the visible subset."""
from panels import *
from cross import chromosome_means


def sets(x):
    for base in ['atac','ac','ub','ring','me3']:
        for label in ['gain','loss','other']:
            yield base+'_'+label,x.source.eq(base)&x.direction.eq(label)
    for base in ['ring','ub']:
        gain=x.source.eq(base)&x.ub_direction.eq('gain')
        for direct in ['gain','loss','other','none']:
            use=gain&x.ring_direction.eq(direct)
            if not use.any():continue
            yield base+'_Uup_R'+direct,use
            for a in ['loss','none']:
                s=use & x.ac_direction.eq(a)
                if s.sum()>0:yield base+'_Uup_R'+direct+'_ac'+a,s
    for k in ['Late','Early','Both']:
        yield 'Frank_'+k,x.source.eq('frank')&x.direction.eq(k)
    for k in ['GC_mature_P63','GC_mature_P14','GC_diff_P14','GC_mature_P4P7','GCP_postnatal']:
        yield k,x.source.eq('lineage')&x.direction.eq(k)


def data():
    x=pd.read_parquet(TAB/'locus_mask.parquet',use_threads=False)
    meta=read(TAB/'dna_mask.tsv')
    data={k:np.full((len(x),3,16,3),np.nan,dtype='f4') for k in SUBSETS}
    for c in AUTO:
        f=KEEP/f'{c}_grid.npz'
        assert meta.loc[meta.chrom.eq(c),'sha256'].unique().tolist()==[hash_file(f)]
        with np.load(f) as z:
            ix=np.flatnonzero(x.chrom.eq(c))
            np.testing.assert_array_equal(ix,z['ids'])
            assert z['samples'].tolist()==LIB
            for k in SUBSETS:data[k][ix]=z[k].reshape(-1,3,16,3)
    for i,r in enumerate(REGIONS[:3]):
        for s in SUBSETS:
            np.testing.assert_array_equal(x[r+'_'+s].gt(0),np.isfinite(data[s][:,i]).all((1,2)))
        # The lab mask partitions the full DNA grid exactly.
        n=x[r+'_all'].to_numpy(dtype=float)
        a,b=[x[r+'_'+s].to_numpy(dtype=float) for s in ['unmasked','masked']]
        assert np.array_equal(n,a+b)
        from_parts=sum(t[:,None,None]*np.nan_to_num(data[s][:,i]) for t,s in zip([a,b],['unmasked','masked']))
        np.testing.assert_allclose(n[:,None,None]*np.nan_to_num(data['all'][:,i]),from_parts,atol=.002,rtol=1e-6)
    return x,data


def summary():
    x,m=data()
    samples=[];header=[];coverage=[]
    for key,take in sets(x):
        t=x[take]
        head=dict(panel=key,n_all=len(t))
        obs=dict(summit_visible=t.summit_unmasked.sum(),center401_clear=t.bases200.eq(401).sum(),
                 center1001_clear=t.bases500.eq(1001).sum(),full4k_clear=t.bases2000.eq(4001).sum(),
                 unmasked401=t.bases200.mean()/401,unmasked1001=t.bases500.mean()/1001,
                 unmasked_flank=(t.bases2000-t.bases500).mean()/3000)
        for tag in SUBSETS:
            for region in ['core','flank']:
                y=t[region+'_'+tag]
                obs[region+'_N_'+tag]=y.sum()
                obs[region+'_any_'+tag]=(y>0).sum()
        coverage.append({**head,**obs})
        base=t.core_all.gt(0)&t.flank_all.gt(0)
        filters=[('all','all',base)]
        for s in SUBSETS[1:]:
            ok=base&t['core_'+s].gt(0)&t['flank_'+s].gt(0)
            filters+= [(s,'all',ok),(s,s,ok)]
        for name,mask_value in [('clear401',t.bases200.eq(401)),('clear1001',t.bases500.eq(1001)),
                   ('clear4k',t.bases2000.eq(4001)),('mostly_4k',t.bases2000.ge(3601))]:
            filters.append((name,'all',base&mask_value))
        for selected,grid,sel in filters:
            if not sel.any():continue
            idx=t.index[sel].to_numpy()
            vals=m[grid][idx].astype(float)
            for region,a in [('core',vals[:,0]),('flank',vals[:,2]),('spatial',vals[:,0]-vals[:,2])]:
                assert np.isfinite(a).all()
                delta=a[:,12:].mean(1)-a[:,8:12].mean(1)
                lo,hi=chromosome_means(t.loc[sel,'chrom'],delta)
                header.append(dict(**head,selection=selected,grid=grid,n=len(a),n_chr=t.loc[sel,'chrom'].nunique(),
                                   region=region,chr_min=lo,chr_max=hi))
                samples.append(a.mean(0))
    mat=np.stack(samples)
    d=estimates(mat)
    rows=[]
    for i,h in enumerate(header):
        a=h.pop('chr_min');b=h.pop('chr_max')
        for j,mark in enumerate(FORMAT):
            rows.append(dict(**h,mark=mark,chr_lo=a[j],chr_hi=b[j],**{k:v[i,j] for k,v in d.items()},
                        **dict(zip(BIO.sample_id,mat[i,:,j]))))
    a=pd.DataFrame(rows)
    write(a,TAB/'cg_effects.tsv.gz',float_format='%.10g')
    b=pd.DataFrame(coverage)
    write(b,TAB/'coverage.tsv')
    show=['atac_loss','atac_gain','ub_gain','ub_Uup_Rgain','ring_gain','ub_Uup_Rgain_acloss','ub_Uup_Rgain_acnone']
    print(b[b.panel.isin(show)][['panel','n_all','summit_visible','center401_clear','center1001_clear',
                                'full4k_clear','unmasked401','unmasked_flank']].round(3).to_string(index=False))
    valid=a.panel.isin(show)&(a.selection==a.grid)&a.grid.ne('masked')
    print(a[valid].pivot(index=['panel','selection','n'],columns=['region','mark'],values='adult').round(3).to_string())


if __name__=='__main__':summary()
