# investigations/nsd_check/overlay.py
"""Overlay mm9 track values on dyads from the previously screened mm10 panel."""
from audit import (np,pd,AUTO,R,W,MM9,OUT,SAVE,ABSENT,GROUPS,digest,write)

AQ=R/'acquisition/results'
SE=R/'sequence/results'
RD=R/'ring_dna/results'
QC=pd.read_csv(OUT/'audit.tsv',sep='\t').set_index(['group','chrom'])
ENC=pd.read_csv(OUT/'encoding.tsv',sep='\t')
GRID=pd.read_csv(SE/'grid.tsv',sep='\t').set_index('chrom')
MOTIFS=pd.read_csv(SE/'cross_assembly.tsv',sep='\t').set_index('chrom')
LIFT=pd.read_csv(RD/'reciprocal_lift.tsv',sep='\t').set_index('chr')
FOLDS=['11','12','21','22']


def panel():
    cols=['chrom','start','n','gc','flag_both','flag_neither','flag_ac_loss','gain_votes','loss_votes']
    cols+=[k+s for k in ('gain','loss','screen') for s in FOLDS]
    tab=pd.read_csv(AQ/'panel_files.tsv',sep='\t').set_index('file')
    for f in ('panel.parquet','windows.parquet'):
        path=(AQ if f=='windows.parquet' else W/'retained/acquisition')/f
        digest(path,tab.loc[f,'sha256'])
        if f=='windows.parquet':
            x=pd.read_parquet(path,columns=cols,use_threads=False)
        else:
            y=pd.read_parquet(path,columns=['chrom','start']+[f'total{i}' for i in [0,1,2,3,8,9,10,11]],use_threads=False)
    assert x[['chrom','start']].equals(y[['chrom','start']])
    # Use the normal control measurements for matching on developmental trajectory.
    for s in FOLDS:
        e,a=map(int,s)
        for key,idx in [('p12',e-1),('adult',a+7)]:
            x[key+s]=(y[f'total{idx}'].astype(float)+y[f'total{idx+2}'])/2
        d=x['adult'+s]-x['p12'+s]
        np.testing.assert_allclose(x['screen'+s],d,atol=1e-5)
        assert ((d>=20)==x['gain'+s]).all() and ((d<=-20)==x['loss'+s]).all()
    assert x.gain11.sum()==83834 and x.loss11.sum()==16318
    assert (x.gain11&x.flag_both).sum()==3259 and (x.gain11&x.flag_ac_loss).sum()==7158
    assert x.n.min()>=5 and (x.start%500==0).all()
    return x


def coordinates(c,x):
    f=W/'retained/sequence'/f'{c}.npz'
    digest(f,GRID.loc[c,'sha256'])
    with np.load(f) as z:
        pos=z['pos']
    f=W/'retained/sequence'/f'{c}_good9.npy'
    digest(f,MOTIFS.loc[c,'sha256'])
    exact=np.unpackbits(np.load(f),count=len(pos)).astype(bool)
    assert len(pos)==MOTIFS.loc[c,'n'] and exact.sum()==MOTIFS.loc[c,'match']
    starts=x.start.to_numpy()
    assert (np.diff(starts)>0).all()
    i=np.searchsorted(starts,pos//500*500).clip(max=len(x)-1)
    member=starts[i]==pos//500*500
    np.testing.assert_array_equal(np.bincount(i[member],minlength=len(x)),x.n)
    good=member&exact
    f=W/'retained/ring_dna'/f'{c}_align.tsv.gz'
    digest(f,LIFT.loc[c,'md5'],'md5')
    alignment=pd.read_csv(f,sep='\t',dtype={'mm9':'i4','mm10':'i4'})
    assert alignment.mm10.is_monotonic_increasing and not alignment.mm9.duplicated().any()
    pair=alignment.iloc[alignment.mm10.searchsorted(pos[good])]
    np.testing.assert_array_equal(pair.mm10,pos[good])
    f=W/'retained/ring_dna'/f'{c}_mm9.npy'
    digest(f,MM9.loc[c,'digest'])
    ref=np.load(f)
    ix=np.searchsorted(ref,pair.mm9)
    np.testing.assert_array_equal(ref[ix],pair.mm9)
    return i[good],ix,pair.strand.eq('-').to_numpy()


def process(c,x):
    i,ix,flip=coordinates(c,x)
    def count(rows):
        return np.bincount(rows,minlength=len(x))
    out={'aligned':count(i),'reversed':count(i[flip])}
    codes={}
    keep=np.ones(len(i),bool)
    for g in GROUPS:
        f=SAVE/f'{g}_{c}.npy'
        digest(f,QC.loc[(g,c),'sha256'])
        k=np.load(f)[ix]
        k[flip]=k[flip,::-1]
        ok=(k!=ABSENT).all(axis=1)
        out[g+'_paired']=count(i[ok])
        keep&=ok
        codes[g]=k
    j=i[keep]
    n=count(j)
    out['shared']=n
    assert (n<=out['aligned']).all() and (out['aligned']<=x.n).all()
    for g in GROUPS:
        legend=ENC.query('group==@g').sort_values('code')
        np.testing.assert_array_equal(legend.code,np.arange(len(legend)))
        k=codes[g][keep]
        raw=legend.observed.to_numpy()[k]
        fraction=legend.unscaled.to_numpy()[k]
        contributors=legend.contributors.to_numpy()[k]
        # For zero, the number of contributors is unknown but at least one.
        minimum=np.maximum(1,contributors)
        ones=np.rint(fraction*minimum)
        fields=dict(raw=raw.mean(1),binary=fraction.mean(1),forward=raw[:,0],reverse=raw[:,1],
                    positive=(k>0).mean(1),partial=((contributors>0)&(contributors<3)).mean(1),
                    known_three=(contributors==3).mean(1),low=ones.mean(1)/3,
                    high=(ones+3-minimum).mean(1)/3)
        for key,v in fields.items():
            total=np.bincount(j,weights=v,minlength=len(x))
            out[g+'_'+key]=np.divide(total,n,out=np.full(len(x),np.nan),where=n>0)
        for k0 in np.unique(j)[::200]:
            np.testing.assert_allclose(out[g+'_raw'][k0],raw[j==k0].mean())
    b=pd.DataFrame(out,index=x.index)
    print(c,b[['aligned','shared','reversed','ncwt_paired','ncko_paired']].sum().to_dict(),flush=True)
    return b


def main():
    x=panel()
    blocks=[process(c,x[x.chrom==c]) for c in AUTO]
    y=pd.concat(blocks).sort_index()
    assert y.index.equals(x.index)
    z=pd.concat([x,y],axis=1)
    for g in GROUPS:
        np.testing.assert_allclose(z[g+'_positive'],z[g+'_partial']+z[g+'_known_three'])
        np.testing.assert_allclose(z[g+'_raw'],(z[g+'_forward']+z[g+'_reverse'])/2)
        assert z[g+'_raw'].isna().equals(z.shared.eq(0))
    print(z[['n','aligned','reversed','ncwt_paired','ncko_paired','shared']].sum())
    print(pd.crosstab(z.gain_votes,z.shared==z.n))
    path=OUT/'windows.parquet'
    z.to_parquet(path,compression='zstd',index=False)
    print(path,z.shape,digest(path))
    assert pd.read_parquet(path,use_threads=False).equals(z)


if __name__=='__main__':
    main()
