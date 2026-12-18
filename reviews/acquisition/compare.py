# reviews/acquisition/compare.py
"""Independent inclusion, window means and pooled effects from the direct raw merge."""
from direct import *
from itertools import product
import bioframe
DATA=R/'investigations/acquisition/results'
MOL=['total','mc','hmc']


def exclude(c,loc):
    # Reconstruct eligibility using Bioframe on the literal BEDs and direct non-ACGT positions.
    masks=[]
    for f in [M/'tads/cre_artifact_blacklist.bed',M/'abc/reference/mm10_merged_blacklist.bed',
              L/'workdir/Func_annotation_v2/mm10_gaps.bed']:
        mask=read(f,usecols=[0,1,2],header=None,names=COLUMNS)
        masks.append(mask.loc[mask.chrom==c])
    with pysam.FastaFile(str(FA)) as db:
        bases=db.fetch(c).upper().encode()
        by=np.frombuffer(bases,'u1')
        n=len(by)//500
        clean=(by[:500*n].reshape(n,500)!=ord('N')).all(1)
    x=pd.DataFrame({'chrom':c,'start':loc,'end':loc+500})
    v=bioframe.count_overlaps(x,pd.concat(masks,ignore_index=True))
    np.testing.assert_array_equal(v.start,loc)
    return (v['count'].values==0)&clean[loc//500]


def load(c):
    path=TARGET/(c+'.bin')
    assert hash_file(path)==read(HERE/'sources.tsv').query('chrom==@c').sha256.item()
    x=np.fromfile(path,DT)
    ref=pd.read_parquet(W/'retained/acquisition/tiles'/(c+'.parquet'),use_threads=False)
    matched=np.searchsorted(x['start'],ref.start)
    np.testing.assert_array_equal(x['start'][matched],ref.start)
    delta=x['sites'][matched]-ref.n.to_numpy()
    assert np.min(delta)>=0
    same=np.flatnonzero(delta==0)
    expected=ref[[f'{k}{j}' for j in range(16) for k in MOL]].to_numpy().reshape(len(ref),16,3)
    error=np.max(np.abs(x['rates'][matched[same]]-expected[same]))
    assert error<1.e-5
    valid=exclude(c,x['start'])
    np.testing.assert_array_equal(valid[matched],ref.clean)
    checks=dict(chrom=c,bins=len(x),direct_grid=int(x['sites'].sum()),original_grid=int(ref.n.sum()),
       extra_windows=len(x)-len(ref),more_sites=int((delta>0).sum()),max_error=error,
       primary_old=int((ref.clean&ref.n.ge(5)).sum()),direct_eligible=int((valid&(x['sites']>=5)).sum()))
    selected=x[valid&(x['sites']>=5)]
    return selected,checks


def indices(stage,group,sex,batch):
    keep=(IDS.stage==stage)&(IDS.condition==group)&(IDS.sex==sex)
    if stage=='P12':
        keep&=IDS.sample_id.str.endswith('-'+str(batch))
    else:keep&=IDS.batch.eq(batch)
    return IDS.index[keep].to_numpy().item()


def pool_ids(e,a,sex,training):
    use=['female','male'] if sex=='both' else [{'F':'female','M':'male'}[sex]]
    arr=[]
    for age,batch in [('P12',e),('adult',a)]:
        for group in (['control'] if training else ['control','mutant']):
            arr.append([indices(age,group,s,batch if training else 3-batch) for s in use])
    return np.array(arr,dtype=int)


def verify(h,offsets):
    out=[];match=[]
    weights=pd.read_parquet(DATA/'age_weights.parquet',use_threads=False)
    estimates=read(DATA/'trajectory_splits.tsv.gz').query("panel=='primary' and unit=='tiles'")
    comparison=read(DATA/'calibrated_splits.tsv').query("model=='quadratic' and match=='fine'")
    # Repeat the 4 directions with separately recovered sample names. No table of
    # previously calculated age effects or genotype differences is used as an input.
    for e,a in product([1,2],[1,2]):
        train=pool_ids(e,a,'both',True)
        test=pool_ids(e,a,'both',False)
        assert not set(train.ravel())&set(test.ravel())
        screen=np.diff(h[:,train,0].mean(axis=-1),axis=1).ravel()
        for sign,tag in [(1,'gain'),(-1,'loss')]:
            take=sign*screen>=20
            expected=estimates[(estimates.group==tag+'20')&(estimates.early==e)&(estimates.late==a)].iloc[0]
            v=h[take].mean(axis=0)[test].mean(axis=1)
            y=dict(early=e,late=a,group=tag,n=int(take.sum()),n_original=int(expected.tiles))
            for j,k in enumerate(MOL):
                early=v[1,j]-v[0,j];adult=v[3,j]-v[2,j]
                for t,p in [('P12',early),('adult',adult),('interaction',adult-early),('normal',v[2,j]-v[0,j])]:
                    key=k+'_'+t
                    y[key]=p
                    y[key+'_error']=p-expected[key]
            out.append(y)
            for sex in ['F','M']:
                sub=weights[(weights.early==e)&(weights.late==a)&(weights.held_sex==sex)&(weights.arm==tag)]
                ids=offsets.get_indexer(pd.MultiIndex.from_frame(sub[['chrom','start']]))
                assert len(np.unique(ids))==len(sub) and min(ids)>=0
                t1=pool_ids(e,a,sex,False).ravel()
                assert np.all(sub.test_early==t1[0]) and np.all(sub.test_adult==t1[2])
                assert np.isclose(sub.weight.sum(),1.)
                mean=np.average(h[ids],axis=0,weights=sub.weight.to_numpy())[t1]
                d0=comparison[(comparison.early==e)&(comparison.late==a)&(comparison.held_sex==sex)&(comparison.arm==tag)]
                assert len(d0)==1
                z=dict(early=e,late=a,sex=sex,group=tag,n=int(len(sub)),age_membership=int(take[ids].sum()))
                for k,b in zip(MOL,mean.T):
                    for j,obs in zip(['P12_ctrl','P12_mut','adult_ctrl','adult_mut','adult','interaction'],
                            [*b,b[3]-b[2],b[3]-b[2]-b[1]+b[0]]):
                        col=k+'_'+j
                        z[col]=obs
                        z[col+'_error']=obs-d0[col].item()
                match.append(z)
    for name,results in [('age',out),('matched',match)]:
        df=pd.DataFrame(results)
        write(df,HERE/f'{name}_checks.tsv',float_format='%.11g')
        big=df.filter(regex='_error$').abs().max().max()
        print(name,'max delta',big,flush=True)
        assert big<.05
        print(df.groupby('group')[['total_adult','mc_adult','hmc_adult','total_interaction']].mean())


def main():
    checks=[];frames=[];arrays=[]
    for c in AUTO:
        x,v=load(c)
        print(v,flush=True)
        checks.append(v)
        arrays.append(x['rates'])
        frames.append(pd.DataFrame({'chrom':c,'start':x['start']}))
    info=pd.DataFrame(checks)
    write(info,HERE/'windows_checked.tsv')
    print(info.sum(numeric_only=True))
    index=pd.MultiIndex.from_frame(pd.concat(frames,ignore_index=True))
    verify(np.concatenate(arrays).astype(float),index)


if __name__=='__main__':main()
