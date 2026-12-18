# investigations/acquisition/exchange.py
"""Enumerate sex and batch restricted genotype exchanges, repeating discovery in each."""
from trajectory import *
import itertools

# Order of the 8 pairs is P12 and adult, then female 1, female 2, male 1, male 2.
CONTROL=np.array([0,1,2,3,8,9,10,11])
MUTANT=CONTROL+4
ALL=np.array(list(itertools.product([False,True],repeat=8)))
assert (BIO.iloc[CONTROL].sex.values==BIO.iloc[MUTANT].sex.values).all()
assert (BIO.iloc[CONTROL].batch.values==BIO.iloc[MUTANT].batch.values).all()


def observed_means(e,a):
    """Returns the two within-age sample numbers selected for each discovery set."""
    train=np.array([e-1,e+1,a+3,a+5])
    test=np.setdiff1d(np.arange(8),train)
    np.testing.assert_array_equal(CONTROL[train],age_indices(e,a)[0])
    np.testing.assert_array_equal(CONTROL[test],age_indices(e,a)[1][[0,2]].ravel())
    return train,test


def collapsed(frame):
    return frame[KEYS].to_numpy(dtype=float).reshape(-1,16,3)


def rows(label,screening,held,block,values,patterns):
    # At a fixed discovery set, the two group windows are the same for each assignment
    # of the four remaining labels. Calculate 16 library means once, before contrasting.
    v_ctrl=np.where(patterns,MUTANT,CONTROL)
    v_mut=np.where(patterns,CONTROL,MUTANT)
    output=[]
    for z in itertools.product([0,1],repeat=4):
        ids=np.flatnonzero(np.all(patterns[:,screening]==z,axis=1))
        assert len(ids)==16
        positions=v_ctrl[ids[0],screening]
        y=values[:,positions,2]
        diff=(y[:,2]+y[:,3]-y[:,0]-y[:,1])*.5
        for tail,flag in [('gain20',diff>=20),('loss20',diff<=-20)]:
            sample=values[flag].sum(axis=0)
            n=int(flag.sum())
            assert n>=100
            ctrl=sample[v_ctrl[ids][:,held]].reshape(16,2,2,3).mean(axis=2)
            mut=sample[v_mut[ids][:,held]].reshape(16,2,2,3).mean(axis=2)
            age_ctrl=ctrl[:,1]-ctrl[:,0]
            age_mut=mut[:,1]-mut[:,0]
            change=mut-ctrl
            d={'normal':age_ctrl,'mut_age':age_mut,'p12':change[:,0],'adult':change[:,1],
               'interaction':age_mut-age_ctrl}
            # These are sums over regions, retaining the arithmetic weights for genome aggregation.
            h=pd.DataFrame({f'{k}_{m}':data[:,j] for m,data in d.items() for j,k in enumerate(METRICS)})
            output.append(h.assign(group=tail,assignment=ids,split=label,n=n,chrom=block))
    return pd.concat(output,ignore_index=True)


def marginal(d):
    group=['assignment','group','split']
    table=d.drop(columns='chrom').groupby(group,as_index=False).sum()
    measures=[k for k in table.columns if k not in [*group,'n']]
    v=table[measures].div(table.n,axis=0)
    table[measures]=v
    assert table.shape[0]==256*2*4
    assert (table.total_normal*table.group.map({'gain20':1,'loss20':-1})>10).all()
    # Average over the 4 non-independent splits before computing ratios.
    by=table.drop(columns='split').groupby(['assignment','group']).mean()
    by['shortfall']=-by.total_interaction/by.total_normal
    by['hmc_residual']=by.hmc_interaction+by.shortfall*by.hmc_normal
    by['mc_residual']=by.mc_interaction+by.shortfall*by.mc_normal
    p=by.xs('gain20',level='group')
    q=by.xs('loss20',level='group')
    fields={'int_gain':p.total_interaction,'int_loss':q.total_interaction,
            'asymmetry_points':q.total_interaction+p.total_interaction,
            'gain_shortfall':p.shortfall,'loss_shortfall':q.shortfall,'asymmetry_fraction':q.shortfall-p.shortfall,
            'adult_gain':p.total_adult,'adult_loss':q.total_adult,'adult_difference':q.total_adult-p.total_adult,
            'hmc_adult_gain':p.hmc_adult,'hmc_adult_loss':q.hmc_adult,
            'hmc_loss_mismatch':q.hmc_residual,'hmc_gain_mismatch':p.hmc_residual}
    estimates=pd.DataFrame(fields)
    stats=[]
    for name,series in estimates.items():
        y=series.to_numpy()
        assert np.isfinite(y).all()
        stats.append(dict(contrast=name,estimate=y[0],min=y.min(),max=y.max(),n=len(y),
                          n_as_extreme=int((abs(y)>=abs(y[0])-1e-9).sum()),
                          p_abs=(abs(y)>=abs(y[0])-1e-9).mean(),
                          p_upper=(y>=y[0]-1e-9).mean(),p_lower=(y<=y[0]+1e-9).mean()))
    estimates['swapped']=[''.join('1' if v else '0' for v in z) for z in ALL]
    write(table,TAB/'exchange_splits.tsv.gz',float_format='%.11g')
    write(estimates.reset_index(),TAB/'exchange_assignments.tsv',float_format='%.11g')
    write(pd.DataFrame(stats),TAB/'exchange.tsv',float_format='%.11g')
    print(pd.DataFrame(stats).round(5).to_string(index=False))
    prior=read(TAB/'trajectory_splits.tsv.gz')
    prior=prior.query("panel=='primary' and unit=='tiles' and group in ['gain20','loss20']").copy()
    prior['split']=10*prior.early+prior.late
    check=table[table.assignment==0].merge(prior,on=['group','split'],suffixes=('_p','_a'),validate='1:1')
    assert len(check)==8
    np.testing.assert_array_equal(check.n,check.tiles)
    for name in measures:
        if name.endswith('_p12'):
            y=check[name]
            z=check[name.replace('_p12','_P12')]
        else:y,z=check[name+'_p'],check[name+'_a']
        np.testing.assert_allclose(y,z,atol=2.e-7)
    print('Passed eight independent group size and 120 genotype/age mean checks.')


def main():
    parts=[]
    for c in AUTO:
        t=monotonic()
        x=load(c,['clean','n',*KEYS],True)
        y=collapsed(x.loc[x.clean&x.n.ge(5)])
        assert np.isfinite(y).all()
        for e,a in FOLDS:
            train,test=observed_means(e,a)
            parts.append(rows(10*e+a,train,test,c,y,ALL))
        print(c,'seconds',round(monotonic()-t,1),flush=True)
    marginal(pd.concat(parts,ignore_index=True))


if __name__=='__main__':main()
