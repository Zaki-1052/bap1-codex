# investigations/polycomb/code/me1_preflight.py
"""Check the historical data joins and reproducibility of the existing K36 comparison."""
from me1_condition import *
if __name__=='__main__':
    x=load_panel()
    w,rows,failed=solve(x,'original',pd.DataFrame(index=x.index))
    assert len(rows)==36 and not failed
    m,n,y=signals(x,'early','map30')
    proof=read(TAB/'raw_early_active_map30.tsv.gz').set_index('landmark').loc[x.landmark]
    np.testing.assert_array_equal(n,proof[m.key])
    print('All P12 counts match at 4752 positions')
    f=chromosome_draws(x.chrom.to_numpy())
    v,g=population_contrast(y,w[:,0],w[:,1],f,statistic='ratio')
    c,b=np.split(v,2)
    print('P12 ratio contrast',np.mean(b-c),'first and second assignment sample',v)
    print('K36 confirmation',np.mean([u['reserved'] for u in rows]))
    np.testing.assert_allclose(np.mean([u['reserved'] for u in rows]),
        read(TAB/'timing_support.tsv').query("population=='primary' and rule=='base'").validation_k36.item(),atol=1e-7)
