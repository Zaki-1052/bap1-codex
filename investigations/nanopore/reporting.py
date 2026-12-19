# investigations/nanopore/reporting.py
"""Retain compact, human-readable numbers behind the principal comparisons."""
from data import np,pd,read,write,TAB


def selected(label,x,index,columns):
    y=x[index+columns]
    write(y,TAB/(label+'.tsv'),float_format='%.10g')
    print(label,y.shape,flush=True)
    return y


def support():
    counts=read(TAB/'coverage.tsv',dtype={'split':str})
    show=counts[counts.group.isin(['stable','loss','gain','gain_both','gain_neither',
                       'gain_ac_loss','gain_ac','loss_ac_loss','loss_ac','all'])].copy()
    show['tile_pct']=100.*show.tiles2/show.base_tiles
    show['dyad_pct']=100.*show.dyads2/show.base_dyads
    x=show.groupby(['group','stage'])[['base_tiles','base_dyads','tiles2','dyads2','tile_pct','dyad_pct']].agg(['min','max'])
    x.columns=['_'.join(k) for k in x.columns]
    write(x.reset_index(),TAB/'eligibility.tsv',float_format='%.10g')
    print(x.reset_index().query("stage=='primary'").round(1).to_string(index=False))


def main():
    support()
    core=read(TAB/'core_slopes.tsv.gz')
    ages=['stable','gain','loss']
    markers=['gain_both','gain_neither','gain_ac_loss','gain_ac','loss_ac_loss','loss_ac']
    groups=ages+markers
    mask=(core.version=='primary')&core.group.isin(groups)
    columns=['value','lo','hi','split_lo','split_hi']
    q=core[mask&(core.model=='common')&core.predictor.isin(['A','TM'])&
           core['sample'].isin(['CBM2','CBM3','tech_2_1','tech_2_2','tech_3_1','tech_3_2','mice','adult_control'])&
           core.outcome.isin(['T','M','H','share_weighted','amount','composition','valid','failed'])]
    selected('replicates',q,['kind','group','sample','predictor','outcome'],columns)
    s=q[(q.kind=='strand')&q.group.isin(ages)]
    print(s[s.outcome.isin(['T','H','share_weighted'])].pivot(index=['group','predictor','outcome'],
                     columns='sample',values='value').round(3).to_string())
    y=core[mask&core['sample'].eq('mice')&core.group.isin(ages)&core.outcome.isin(['H','T','share_weighted'])&
           core.predictor.isin(['TM','TH','both_TET','E1','E2','A','B','D1'])]
    selected('preference_comparison',y,['kind','group','model','predictor','outcome'],columns)
    e=read(TAB/'endpoint_matches.tsv.gz')
    y=e[e.width.eq(5)&e.arm.eq('loss_minus_reference')&e.metric.isin(
            ['h_late','h_early','s_late','s_early','TM_ACE_H','TM_nanopore_H','mean_ACE_H','mean_nanopore_H'])]
    selected('endpoint_key',y,['tissue','kind','reference','metric'],columns)
    for sensor in ['cortex','cerebellum']:
        measure='TM_'+('ACE_H' if sensor=='cortex' else 'nanopore_H')
        print(y[y.tissue.eq(sensor)&y.metric.isin(['h_late',measure])].round(3).to_string(index=False))
    cols=['group','variable','outcome']
    x=read(TAB/'phenotype_effects.tsv.gz')
    a=x[(x.version=='primary')&x['sample'].eq('mean')&x.outcome.isin(
        ['total_adult','total_normal','total_interaction','total_P12','H_adult','M_adult'])&
        x.model.isin(['quality','screen','sequence','none'])]
    selected('response_key',a,cols+['model'],columns)
    b=read(TAB/'phenotype_individual.tsv.gz',dtype={'split':str})
    b=b[b.model.eq('quality')&(b.version=='primary')&b.outcome.eq('total_adult')]
    m=b.groupby(['group','variable','sex','adult_held']).value.mean().reset_index()
    paired=m.groupby(['group','variable']).value.mean().reset_index()
    ref=a[a.model.eq('quality')&a.outcome.eq('total_adult')].set_index(['group','variable'])
    np.testing.assert_allclose(paired.value,ref.loc[pd.MultiIndex.from_frame(paired[['group','variable']]),'value'],atol=1.e-8)
    write(m,TAB/'response_adult_pools.tsv',float_format='%.10g')
    print(m.pivot(index=['group','variable'],columns=['sex','adult_held'],values='value').round(3).to_string())
    cv=[]
    for name in ['phenotype','additional']:
        v=read(TAB/f'{name}_predict.tsv.gz')
        v=v[v.outcome.eq('total_adult')&v.model_score.eq('increment')]
        if name=='phenotype':v=v[(v.version=='primary')&v['sample'].eq('mean')]
        else:v=v[~v.model.eq('replicate')]
        cv.append(v[['group','model',*columns]])
    scores=pd.concat(cv,ignore_index=True)
    write(scores,TAB/'predictive_value.tsv',float_format='%.10g')
    print(scores[scores.group.isin(['gain','gain_both','loss','loss_ac_loss'])].round(4).to_string(index=False))
    direct=read(TAB/'response_pairs.tsv.gz')
    direct=direct[(direct['sample']=='mice')&direct.unit.eq('difference')&
                  direct.metric.isin(['adult','orient_fail','ont_T','ctrl_adult'])]
    selected('direct_response',direct,['group','spec','metric'],columns)
    print(direct[direct.group.isin(['gain','gain_both','loss_ac_loss'])&direct.metric.eq('adult')].round(3).to_string(index=False))


if __name__=='__main__':main()
