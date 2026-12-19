# investigations/nsd_check/verify.py
"""Check track coding and a subset of regions without the saved track extracts."""
from audit import (np,pd,pyBigWig,TRACKS,AUTO,GROUPS,W,OUT,write)
from contextlib import ExitStack


def coding():
    e=pd.read_csv(OUT/'encoding.tsv',sep='\t')
    a=pd.read_csv(OUT/'audit.tsv',sep='\t')
    rates=[]
    for group in GROUPS:
        d=e[e.group==group].copy()
        dest=a[(a.group==group)&a.chrom.isin(AUTO)]
        assert dest.bases.sum()==d.autosome.sum()
        # Estimate the constants from full singleton values and reconstruct distant modes.
        full=d[d.contributors==1].set_index('positive').observed.to_dict()
        for row in d[d.positive!='none'].itertuples():
            check=sum(full[k] for k in row.positive)/row.contributors
            np.testing.assert_allclose(check,row.observed,rtol=0,atol=1e-7)
        for scope in ['autosome','chrX','chrY']:
            count=d[scope]
            total=count.sum()
            info=dict(group=group,scope=scope,bases=total,zero=count[d.contributors==0].sum(),
                score=(count@d.observed)/total,unscaled=(count@d.unscaled)/total,
                pos_single=count[d.contributors==1].sum(),pos_two=count[d.contributors==2].sum(),
                pos_three=count[d.contributors==3].sum())
            for k in 'abc':
                info['positive_'+k]=count[d.positive.str.contains(k)].sum()
                info['sole_'+k]=count[(d.positive==k)&(d.contributors==1)].sum()
            assert sum(info[key] for key in ['zero','pos_single','pos_two','pos_three'])==total
            rates.append(info)
    stats=pd.DataFrame(rates)
    print(stats.to_string(index=False))
    write(stats,'support_codes.tsv')


def direct():
    x=pd.read_parquet(OUT/'windows.parquet',use_threads=False)
    rng=np.random.default_rng(1827)
    evidence=[]
    with ExitStack() as stack:
        books={}
        for g in GROUPS:
            name=TRACKS[TRACKS.file.str.contains(f'_{g}_')].file.item()
            books[g]=stack.enter_context(pyBigWig.open(str(W/'downloads/inside_genes'/name)))
        for c in AUTO:
            # Include windows with missing dyads and strand reversals when they exist.
            a=x[x.chrom==c]
            ids=np.unique(np.concatenate([rng.choice(t.index,min(6,len(t)),replace=False) for t in
                [a[a.n==a.shared],a[a.shared<a.aligned],a[a.reversed>0],a[a.aligned<a.n]]]))
            with np.load(W/'retained/sequence'/f'{c}.npz') as z:
                position=z['pos']
            ok=np.unpackbits(np.load(W/'retained/sequence'/f'{c}_good9.npy'),count=len(position))
            frame=pd.read_csv(W/'retained/ring_dna'/f'{c}_align.tsv.gz',sep='\t').set_index('mm10')
            for j in ids:
                row=x.loc[j]
                inregion=(position>=row.start)&(position<row.start+500)
                assert inregion.sum()==row.n
                loc=position[inregion&(ok==1)]
                pairs=frame.loc[loc]
                assert len(pairs)==row.aligned
                obs={g:[] for g in GROUPS}
                for p in pairs.itertuples():
                    values={g:b.values(c,p.mm9,p.mm9+2) for g,b in books.items()}
                    if np.isfinite(list(values.values())).all():
                        for g in GROUPS:
                            obs[g].append(values[g] if p.strand=='+' else values[g][::-1])
                for g in GROUPS:
                    assert len(obs[g])==row.shared
                    if row.shared>0:
                        data=np.array(obs[g])
                        np.testing.assert_allclose([data.mean(),data[:,0].mean(),data[:,1].mean()],
                            [row[g+'_'+k] for k in ['raw','forward','reverse']],rtol=0,atol=2e-12)
                    else:
                        assert np.isnan(row[g+'_raw'])
                evidence.append(dict(chrom=c,start=row.start,n=row.n,aligned=len(pairs),reversed=row.reversed,
                                     shared=len(obs['ncwt'])))
    v=pd.DataFrame(evidence)
    print('verified windows',len(v),v[['n','aligned','reversed','shared']].sum().to_dict())
    write(v,'verification.tsv')


def independently_stratified():
    x=pd.read_parquet(OUT/'windows.parquet',use_threads=False)
    a=x[x.gain11&(x.n==x.shared)&(x.flag_both^x.flag_ac_loss)].copy()
    a['delta']=(a.ncko_raw-a.ncwt_raw)*100
    contrasts=pd.read_csv(OUT/'contrasts.tsv',sep='\t')
    primary=contrasts.query("fold=='11' and support=='complete' and left=='KR' and right=='Ac'").set_index('model')
    for model,cols in [('unweighted',[]),('trajectory',['p12','adult']),
                       ('trajectory_sequence',['p12','adult','gc_bin','dyad_bin'])]:
        a['p12']=np.floor(a.p1211/5)
        a['adult']=np.floor(a.adult11/5)
        a['gc_bin']=np.floor(a.gc/25)
        a['dyad_bin']=pd.cut(a.n,[4,6,9,14,np.inf],labels=False)
        a['overall']=0
        groups=a.groupby(['overall']+cols+['flag_both']).delta
        counts=groups.size().unstack('flag_both',fill_value=0)
        means=groups.mean().unstack('flag_both')
        mass=counts.min(axis=1)
        estimate=((means[True]-means[False])*mass).sum()/mass.sum()
        print(model,estimate)
        np.testing.assert_allclose(estimate,primary.at[model,'change_raw'],atol=1e-9)


if __name__=='__main__':
    coding()
    direct()
    independently_stratified()
