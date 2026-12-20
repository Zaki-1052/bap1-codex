# investigations/discordance/code/panels.py
"""Build the compact panel for independent, local recalculation."""
from itertools import product
from pathlib import Path
import sys
from regions import R, TAB, FATE, WINDOW, BIG, ZONES, np, pd, read, write

VERIFY=R/'verification/regions'
REMATCH=R/'investigations/masking/results/rematch_ub_6_windows.parquet'
ACTIONS=['U','A','both','neither','upup']
CONTEXT=['CAC','other_CA','CC','CTC']
MAIN=['core','mid','outer','full','region']
ALL=list(ZONES)

def get_weights(regions):
    """Original control-based selection and pair-specific weights, never pooled for estimating CG."""
    w=regions.loc[regions.panel.eq('window')].set_index('ref')
    out=[]
    def tag(v,scenario):
        x=v.copy()
        x=x.join(w[['row','start','chrom']],on='site',rsuffix='_orig',validate='many_to_one')
        for k in ['start','chrom']:
            assert x[k].equals(x[k+'_orig']) or np.array_equal(x[k],x[k+'_orig'])
        x['comparison']=scenario
        assert not x[['row','weight','group']].isna().any(axis=None)
        out.append(x)
    x=read(VERIFY/'windows.tsv.gz')
    q=read(VERIFY/'assignments.tsv')
    for a in q.itertuples():
        u=x.loc[x[a.column]>0,['group','site','chrom','start',a.column]].rename(columns={a.column:'weight'})
        u['assignment']=a.column
        tag(u,'original')
    raw=pd.read_parquet(REMATCH)
    raw['assignment']='w'+raw.early.astype(str)+raw.adult.astype(str)+raw.test_sex
    r=raw[raw.scenario.eq('read_only')].rename(columns={'arm':'group'})
    tag(r,'raw_U')
    a=pd.read_parquet(FATE,columns=['row','center','chrom','group','early','late'])
    base=regions.loc[regions.panel.eq('ring'),['row','center','chrom','ref']]
    b=a.rename(columns={'row':'ref'}).merge(base,on=['ref','center','chrom'],validate='many_to_one')
    assert len(b)==len(a)
    for sex in ['F','M']:
        b['assignment']='w'+b.early.astype(str)+b.late.astype(str)+sex
        b['weight']=1/b.groupby(['group','assignment']).row.transform('size')
        b['comparison']='ring'
        out.append(b.copy())
    keep=['row','comparison','assignment','group','weight']
    t=pd.concat([i[keep] for i in out],ignore_index=True)
    assert not t.duplicated(keep[:-1]).any()
    np.testing.assert_allclose(t.groupby(keep[1:-1]).weight.sum(),1.,atol=1e-7)
    return t

def export():
    r=pd.read_parquet(TAB/'regions.parquet')
    t=get_weights(r)
    t.to_parquet(TAB/'weights.parquet',index=False)
    r=r[r.panel.eq('element')|r.row.isin(t.row)]
    print(r.groupby('panel').size())
    r.to_parquet(TAB/'panel.parquet',index=False)
    masks=[]
    for zone in ALL:
        x=pd.read_parquet(BIG/'profile'/f'{zone}.parquet',use_threads=False)
        assert np.array_equal(x.row,x.index)
        x=x.loc[r.row].copy()
        if zone=='core':
            tt=x.loc[r.panel.eq('window')]
            assert (tt.nCG==r.loc[tt.index,'n']).all()
        m=x[['row','nCG','nCAC','nCC','nCTC','nother_CA','nCG5','width','readable','readCG']]
        masks.append(m.set_index('row').add_prefix(zone+'_'))
        # Per-pool fractions, coverage and exact-depth sensitivity in a uniform matrix.
        x.to_parquet(TAB/f'dna_{zone}.parquet',index=False,compression='zstd')
    m=pd.concat(masks,axis=1)
    ok=(m[[z+'_n'+j for z in MAIN for j in ['CG',*CONTEXT]]]>0).all(axis=1)
    q=r.panel.eq('element')&r.clean&r.n_atac.gt(0)&ok
    sets=pd.DataFrame(index=m.index)
    sets['main']=q
    sets['distal']=q&r.distal
    sets['promoter']=q&r['prom']
    sets['single']=q&r.n_atac.eq(1)
    sets['one_peak']=q&r.active25.eq(1)
    sets['strict']=q&(m.core_nCG5>=3)&(m.core_nCAC>=5)&(m.core_readable>=400)
    sets['full']=r.panel.eq('element')&r.full_clean&(m[[f'full_n{j}' for j in ['CG',*CONTEXT]]]>0).all(axis=1)
    sets['any']=r.panel.eq('element')&r.full_clean&m.full_nCG.gt(0)
    sets['multi']=q&(m[[z+'_n'+j for z in ALL for j in ['CG',*CONTEXT]]]>0).all(axis=1)&r.far_clean
    sets['windows']=~r.panel.eq('element')&r.clean&ok
    sets['chosen']=~r.panel.eq('element')&r.clean
    sets['profiles']=~r.panel.eq('element')&r.far_clean&(m[[z+'_n'+j for z in ALL for j in ['CG',*CONTEXT]]]>0).all(axis=1)
    sets.reset_index().to_parquet(TAB/'support.parquet',index=False)
    print(sets.sum())
    print('positive chromatin weights',t.groupby(['comparison','group']).row.nunique())
    print('support by group',t.join(sets,on='row').groupby(['comparison','group'])[['windows','chosen','profiles']].mean())

if __name__=='__main__': export()
