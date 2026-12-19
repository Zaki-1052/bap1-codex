# investigations/polycomb/code/methyl_tri_checks.py
"""Check the additional K36me3 fits against independent count-table reductions.

This script only uses final population weights, group summaries and the
published calculation tables. It does not invoke the fitting pipeline.
"""
from pathlib import Path
import numpy as np
import pandas as pd

from helpers import R,TAB,read,write

HELD=[f'RNAseqLate{gt}{i}' for gt in ('Ctrl','Mut') for i in (3,5,6,7)]
ARMS=['lowM_lowK','lowM_highK','highM_lowK','highM_highK']
CONTRASTS={
    'M_average':[-.5,-.5,.5,.5],
    'K_average':[-.5,.5,-.5,.5],
    'lowM_highK_minus_highM_lowK':[0,1,-1,0],
    'high_both_minus_low_both':[-1,0,0,1],
    'difference_of_differences':[1,-1,-1,1],
}
TOCHECK={'library':['control','both','control_all','both_all'],
         'public':['public_subset','public_tri'],'component':['subtract_A','subtract_B']}


def outcomes(keys):
    for point in ['early','adult']:
        samples=read(TAB/f'raw_{point}_samples.tsv').sort_values(['condition','rep'])
        assert samples.rep.to_list()==[1,2,3,4]*2
        q=read(TAB/f'raw_{point}_active_map30.tsv.gz').set_index('landmark').loc[keys.landmark]
        np.testing.assert_array_equal(q[['chrom','start','end']],keys[['chrom','start','end']])
        yield point,np.log2(q[samples.key].to_numpy()/samples.map30.to_numpy()[None,:]*1.e6+.25)
    q=read(TAB/'window_rna_counts.tsv.gz')
    q=q[q.region.eq('local')].set_index('landmark').loc[keys.landmark]
    np.testing.assert_array_equal(q[['chrom','start','end']],keys[['chrom','start','end']])
    depth=read(TAB/'window_rna_metadata.tsv').set_index('sample').loc[HELD,'effective'].to_numpy()
    yield 'rna_exact',np.log2(q[HELD].to_numpy()/depth[None,:]*1.e6+.25)
    location=pd.MultiIndex.from_arrays([keys.chrom,(keys.center//25000)*25000])
    r=read(R/'investigations/contacts/results/rna_bin_logcpm.tsv.gz').set_index(['chrom','start'])
    assert r.index.is_unique
    yield 'rna_25kb',r.loc[location,HELD].to_numpy()
    if keys.in_760.eq(1).all():
        path=R/'investigations/rna/tables'
        r=read(path/'public_rnaseq_biology.tsv').set_index('public_name').loc[HELD]
        assert r.stage.eq('adult').all() and r.condition.to_list()==['ctrl']*4+['mut']*4
        t=read(path/'salmon_joint_unadjusted_normalized_counts.tsv').set_index('gene_id')
        yield 'gene_RNA',np.log2(t.loc[keys.id10,r.accession].to_numpy()+.5)


def summary(population,keys,suite,source):
    stem=f'methyl_tri_{population}_{suite}_'
    bad=read(TAB/(stem+'unsupported.tsv'))
    coverage=read(TAB/(stem+'checks.tsv.gz'))
    weights=read(TAB/(stem+'weights.tsv.gz'))
    assigned=read(TAB/(stem+'arms.tsv.gz'))
    effects=read(TAB/(stem+'effects.tsv'))
    assert len(bad)+len(coverage)==288*len(TOCHECK[suite])
    assert coverage.converged.all() and not coverage.duplicated(['kind','split','fold']).any()
    assert set(coverage.kind)<=set(TOCHECK[suite])
    supported=[k for k in TOCHECK[suite] if coverage.kind.eq(k).sum()==288]
    assert set(supported)==set(weights.kind)
    if suite=='component':
        raw=read(TAB/f'methyl_tri_{population}_library_weights.tsv.gz')
        table=raw[raw.kind.eq('both_all')]
        for half in ['A','B']:
            weights=pd.concat([weights,table.assign(kind='intact_'+half)],ignore_index=True)
    assert set(weights.kind)==set(effects.kind)
    checks=[];arms=[];answers=[]
    for kind,q in weights.groupby('kind'):
        np.testing.assert_array_equal(q.landmark,keys.landmark)
        w=q[ARMS].to_numpy()
        assert np.min(w)>=0
        np.testing.assert_allclose(w.sum(axis=0),1.,atol=1.e-10)
        if kind=='public_subset':
            np.testing.assert_allclose(w,keys[ARMS].to_numpy(),atol=1.e-12)
        stamp=dict(population=population,suite=suite,kind=kind)
        if kind in supported:
            z=coverage[coverage.kind==kind]
            assert z.minimum_ess.min()>=(20 if population=='genes' else 40)
            assert z.max_smd.max()<1.e-6 and z.final_gradient.max()<1.e-8
            notes=dict(fits=len(z),bfgs_precision_stops=(~z.bfgs_success).sum(),min_ess=z.minimum_ess.min(),
                       max_smd=z.max_smd.max(),max_final_gradient=z.final_gradient.max(),
                       max_weight_change=z.max_weight_change.max(),min_avg_ess=(1./np.sum(w**2,axis=0)).min())
            a=assigned[assigned.kind==kind]
            assert len(a)==4*len(z) and not a.duplicated(['split','fold','arm']).any()
            selections=a[['choose_k','baseline_k_ids','verify_k','choose_m','baseline_m_id','verify_m']].drop_duplicates()
            assert len(selections)==288
            for i in selections.itertuples(index=False):
                assert sorted(map(int,(i.choose_k+','+i.baseline_k_ids+','+i.verify_k).split(',')))==list(range(1,7))
                assert sorted([*map(int,i.choose_m.split(',')),i.baseline_m_id,i.verify_m])==[1,2,3,4]
            columns=['selected_m','selected_k','checked_m','checked_k','baseline_m','baseline_k','ub_d','ac_d',
                    'tri_check_control','tri_check_delta','tri_mean_control','tri_mean_change']
            middle=a.groupby('arm')[columns].mean().loc[ARMS]
            for key in ['baseline_m','baseline_k','ub_d','ac_d']:
                assert np.ptp(middle[key])<1.e-7
            if kind in ['control','both','control_all','both_all','public_tri']:
                same={'control':['tri_base'],'both':['tri_base','tri_delta'],
                      'control_all':['tri_mean_control'],'both_all':['tri_mean_control','tri_mean_change'],
                      'public_tri':['p21']}[kind]
                for key in same:
                    spread=a.pivot(index=['split','fold'],columns='arm',values=key)
                    assert np.max(np.ptp(spread.to_numpy(),axis=1))<1.e-7
            for contrast,vector in CONTRASTS.items():
                derived=np.asarray(vector)@middle.to_numpy()
                arms.append(dict(**stamp,contrast=contrast,**dict(zip(columns,derived,strict=True))))
        else:
            notes=dict(fits=0)
        errors=[]
        for name,table in source.items():
            used=[0,1,2,3]
            if suite=='component' and name=='adult':
                used=[2,3] if kind.endswith('_A') else [0,1]
            # Compute each genotype response first, using unweighted biological
            # libraries. Apply the two linear contrasts only after differencing.
            first=table[:,used].mean(axis=1)
            second=table[:,np.array(used)+4].mean(axis=1)
            result=effects[(effects.kind==kind)&(effects.outcome==name)&(effects.scale=='meanlog')&
                           (effects['mode']!='unique')].set_index('contrast')
            for field,vector in CONTRASTS.items():
                v=(w@np.asarray(vector))@(second-first)
                z=result.loc[field]
                errors.append(abs(v-z.estimate))
                answers.append(dict(**stamp,outcome=name,contrast=field,estimate=z.estimate,
                      low=z.low,high=z.high,chr_low=z.chr_low,chr_high=z.chr_high,
                      check=v,sample_size=len(used)))
        assert max(errors)<1.e-9
        checks.append(dict(**stamp,**notes,verified=len(errors),max_difference=max(errors)))
    return checks,arms,answers


def run():
    report=[];diagnostics=[];contrasts=[]
    for population,n in [('main',4752),('genes',760)]:
        keys=read(TAB/f'methyl_keys_{population}.tsv')
        assert len(keys)==n and keys.landmark.is_unique
        source=dict(outcomes(keys))
        for suite in TOCHECK:
            checks,arms,answers=summary(population,keys,suite,source)
            report.extend(checks);diagnostics.extend(arms);contrasts.extend(answers)
    a=pd.DataFrame(report);b=pd.DataFrame(diagnostics);z=pd.DataFrame(contrasts)
    write(a,TAB/'methyl_tri_verification.tsv')
    write(b,TAB/'methyl_tri_contrasts.tsv')
    write(z,TAB/'methyl_tri_compact.tsv')
    print(a.to_string(index=False))
    print('Checked',a.verified.sum(),'mean-log contrasts. Maximum error',a.max_difference.max())
    print(z[(z.contrast=='lowM_highK_minus_highM_lowK')&(z.outcome=='gene_RNA')].round(4).to_string(index=False))


if __name__=='__main__':
    run()
