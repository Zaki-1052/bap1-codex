# research/reviews/synthesis_activity/code/check.py
"""Read-only independent checks from portable results and the historical weights."""
from pathlib import Path
from itertools import combinations,product
import os
import numpy as np
import polars as pl
import scipy
from scipy import stats

D=Path(__file__).resolve().parents[1]
R=Path(os.environ.get('RESEARCH',D.parents[1]))
O=D/'results'
H=R/'investigations/nuclear/results'


def tsv(path):
    return pl.read_csv(path,separator='\t')


def check():
    print('Polars',pl.__version__,'SciPy',scipy.__version__,'NumPy',np.__version__)
    x=pl.read_parquet(O/'matrix.parquet').filter(pl.col('panel')=='lineage')
    w=pl.read_parquet(H/'history_weights.parquet').filter((pl.col('model')=='all_measured')&(pl.col('target')=='Zhao'))
    key=['source_index','chrom','center']
    z=x.join(w,on=key,how='inner',validate='1:1').sort(key)
    assert len(z)==len(w)==14519
    assert (z['w_high']>0).sum()==7300 and (z['w_low']>0).sum()==7219
    f=tsv(H/'normal_lineage_scores.tsv.gz')
    cond=z.join(f,on=key,how='inner',validate='1:1').sort(key)
    ext=tsv(O/'specificity_balance.tsv').filter((pl.col('target')=='Zhao')&(pl.col('subset')=='all'))
    for stage in ['d4','d8','d14','Zhao','Frank']:
        val=cond.select(*[(pl.col(stage)*pl.col('w_'+name)).sum().alias(name) for name in ['high','low']]).to_numpy()[0]
        exp=ext.filter(pl.col('feature')==stage).select('high','low').to_numpy()[0]
        np.testing.assert_allclose(val,exp,atol=1.e-9)
        print('Normal',stage,val)
    libs=tsv(O/'libraries.tsv').filter(pl.col('age')=='adult')
    raw=z.unpivot(on=libs['sample'].to_list(),index=['w_high','w_low'],variable_name='sample',value_name='frags')
    total=raw.group_by('sample').agg(*[(pl.col('w_'+name)*pl.col('frags')).sum().alias(name) for name in ['high','low']])
    total=total.join(libs,on='sample',how='inner',validate='1:1').sort(['mark','genotype','sample'])
    for mark in ['ac','ub']:
        data=total.filter(pl.col('mark')==mark)
        ctrl=(data['genotype']=='ctrl').to_numpy()
        estimates={}
        for name in ['high','low']:
            y=np.log2((data[name]*1.e6/data['total']).to_numpy())
            estimates[name]=y[~ctrl].mean()-y[ctrl].mean()
        obs=np.log2((data['high']/data['low']).to_numpy())
        delta=obs[~ctrl].mean()-obs[ctrl].mean()
        np.testing.assert_allclose(delta,estimates['high']-estimates['low'],atol=1.e-12)
        expected=tsv(O/'context.tsv').filter((pl.col('target')=='Zhao')&(pl.col('model')=='all_measured')&(pl.col('mark')==mark)&(pl.col('zone')=='center')&(pl.col('age')=='adult'))['delta'].item()
        assert np.isclose(delta,expected,atol=1e-9)
        print('Contrast',mark,estimates,delta)
        if mark=='ub':continue
        limits=tsv(O/'history_check_lp.tsv').filter((pl.col('target')=='Zhao')&(pl.col('age')=='adult')).sort('sample')['lp_high'].to_numpy()
        assert len(limits)==5
        print('Largest control bound',max(limits),'smallest mutant',min(obs[~ctrl]))
        assert max(limits)<min(obs[~ctrl])
        # Independently work within collection. Bounds use LP output, not the fractional optimizer.
        dates=data['date'].to_numpy()
        response=obs.copy()
        response[ctrl]=limits
        centered=response.copy()
        choices=[]
        for date in np.unique(dates):
            mask=dates==date
            centered[mask]-=centered[mask].mean()
            labels=list(combinations(np.flatnonzero(mask),int(mask.sum()/2)))
            choices.append(labels)
        b=centered[~ctrl].mean()-centered[ctrl].mean()
        rss=((centered-(.5-ctrl.astype(int))*b)**2).sum()
        se=np.sqrt(rss/6*4./len(response))
        ci=b+np.array([-1,1])*se*stats.t.ppf(.975,6)
        print('Adult residual over the mean bound',b,ci)
        expected=tsv(O/'history_intervals.tsv').filter((pl.col('target')=='Zhao')&(pl.col('model')=='all_measured')&(pl.col('age')=='adult')&(pl.col('parameter')=='gap_upper')).select('delta','lo','hi').to_numpy()[0]
        np.testing.assert_allclose(np.r_[b,ci],expected,atol=1.e-9)
        # Held external weights. A sharp null check of the ordinary contrast, not a test of mechanisms.
        ref=[]
        for perm in product(*choices):
            choose=np.zeros(10,bool)
            choose[np.concatenate(perm)]=True
            ref.append(obs[~choose].mean()-obs[choose].mean())
        assert len(ref)==72
        print('Ordinary adult contrast, absolute value at least observed under all within-date exchanges:',
              (np.abs(ref)>=abs(delta)-1.e-12).sum(),'of',len(ref))
    # Check the signs and ranges used in the first figure against its quintile table.
    vals=tsv(O/'quintiles.tsv').filter((pl.col('target')=='Zhao')&(pl.col('age')=='adult'))
    assert len(vals)==15
    assert vals.filter(pl.col('rank')==1)['effect'].max()<0 and vals.filter(pl.col('rank')>=3)['effect'].min()>.23
    print('Adult rank-specific effects:',vals.group_by('rank').agg(pl.col('effect').min().alias('min'),
          pl.col('effect').mean().alias('mean'),pl.col('effect').max().alias('max')).sort('rank'))
    # Rebuild the second figure summary directly from the values used in each split.
    dec=tsv(O/'deciles.tsv').filter((pl.col('subset')=='original')&(pl.col('panel').is_in(['lineage','frank'])) &
                                   (((pl.col('mark')=='ac')&(pl.col('zone')=='center'))|
                                    ((pl.col('mark')=='ub')&(pl.col('zone')=='shoulders'))))
    key=['panel','age','mark','zone']
    res=dec.with_columns((pl.col('mut_cpm')/pl.col('ctrl_cpm')).log(2).alias('r'))
    res=res.with_columns((pl.col('r')-pl.col('r').mean().over(key+['ac_hold'])).alias('s'))
    tab=res.group_by(key+['bin']).agg(pl.col('s').mean().alias('avg'))
    verified=tab.join(tsv(O/'figure_deciles.tsv'),on=key+['bin'],how='inner',validate='1:1')
    assert len(verified)==80
    np.testing.assert_allclose(verified['avg'],verified['mean_shift'],atol=1.e-9)
    print('All checks passed.')


if __name__=='__main__':
    check()
