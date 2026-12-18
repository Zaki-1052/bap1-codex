# investigations/nuclear/history_direct.py
"""Compare the two residual rankings in the same Bap1 libraries and in held-out control splits."""
from history import *
from scipy.stats import t as student

def main():
    lib=read(TAB/'history_libraries.tsv.gz')
    loc=read(TAB/'history_chromosomes.tsv.gz')
    output=[]
    for model,group in lib.groupby('model'):
        a,b=[group[group.target.eq(name)].reset_index(drop=True) for name in ['Frank','Zhao']]
        assert a[['track','mark','method','stage']].equals(b[['track','mark','method','stage']])
        d=a.copy()
        d['contrast']=d.contrast-b.contrast
        for result in test_scores(d):
            cols=dict(model=model,**result)
            if result['method']!='average_log':
                x=loc[(loc.model==model)&(loc.stage==result['stage'])&(loc.mark==result['mark'])].set_index('target')
                assert len(x)==2
                np.testing.assert_allclose(result['delta'],x.loc['Frank','value']-x.loc['Zhao','value'],atol=1.e-7)
            output.append(cols)
    z=pd.DataFrame(output)
    write(z,TAB/'history_direct.tsv.gz',float_format='%.11g')
    t=read(TAB/'temporal_split_effects.tsv.gz')
    u=t.pivot(index=['model','stage','mark','method','c','h'],columns='target',values='delta').reset_index()
    u['contrast']=u.Frank-u.Zhao
    v=u.groupby(['model','stage','mark','method']).contrast.agg(['mean','min','max']).reset_index()
    write(v,TAB/'history_direct_splits.tsv',float_format='%.10g')
    print(z.query("method!='average_log' and model in ['raw','all_measured'] and stage=='adult' and mark in ['ac','atac','ub','core_sum','focal_hmc']")[
        ['model','stage','mark','delta','lo','hi']].round(3).to_string(index=False))
    print(v.query("method!='average_log' and model=='study_both' and stage=='adult' and mark in ['ac','atac','ub','core_sum','focal_hmc']").round(3).to_string(index=False))


if __name__=='__main__':main()
