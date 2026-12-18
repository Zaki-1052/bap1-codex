# investigations/contacts/code/legacy_marks.py
"""Reproduce the lab's six-mark ORs and distinguish missing from non-increasing peaks."""
from common import *
import statsmodels.api as sm
import shutil
BASE=MAR/'biomodal/downstream'
OLD=BASE/'plots/visualizations/tables'
SRC=BASE/'scripts/viz_sections'
FILES=['h3k36_combined_gene_profile','diffbind_gene_level_all_marks','extended_logistic_regression_6mark',
       'h3k36me2_gene_level_summary','dnmt3a_vs_dnmt3b_pathway_attribution','dnmt3a_interaction_results']
def main():
    info()
    paths=[OLD/(f+'.tsv') for f in FILES]
    summary,binding,previous,peaks=(pd.read_csv(p,sep='\t') for p in paths[:4])
    assert summary.gene.is_unique and binding.gene.is_unique and len(summary)==20915
    assert peaks.me2_fdr.max()<.05
    columns=['atac_fold','k27ac_fold','k27me3_fold','k119ub_fold','me2_fold','me3_fold']
    d=summary.merge(binding[['gene','k119ub_fdr','atac_fdr','k27ac_fdr','k27me3_fdr']],on='gene',validate='one_to_one')
    d['hyper']=d.mc_sig&d.mc_diff.gt(0.)
    d['complete']=d[columns].notna().all(axis=1)
    passed=d[d.complete]
    xx=sm.add_constant(passed[columns])
    f=sm.GLM(passed.hyper.astype(float),xx,family=sm.families.Binomial()).fit()
    ref=previous.set_index('term')['estimate'].reindex(columns)
    fit=pd.DataFrame({'legacy':ref,'reproduced':f.params.reindex(columns),'SE':f.bse.reindex(columns)})
    fit['OR']=np.exp(fit.reproduced)
    fit['lo']=np.exp(fit.reproduced-1.959964*fit.SE)
    fit['hi']=np.exp(fit.reproduced+1.959964*fit.SE)
    fit['genes']=len(passed);fit['n_hyper']=int(passed.hyper.sum())
    print('OR fits',fit.to_string())
    np.testing.assert_allclose(fit.legacy,fit.reproduced,atol=1.e-6)
    tsv(fit.rename_axis('term').reset_index(),'legacy_6mark.tsv')
    gains=[]
    for name in ['k119ub','me2','me3']:
        gains.append(d[name+'_fdr'].lt(.05)&d[name+'_fold'].gt(0))
    u,k,t=gains
    d['label']=np.select([u&t,u&k,u,t,k],['U+K3','U+K2','U','K3','K2'],default='unknown')
    h=d[d.hyper]
    # R exported the pathway label with literal embedded newlines and no quotes.
    data=paths[4].read_text().splitlines()
    assert len(data)==1+2*len(h)
    ids=[data[i].split('\t')[0] for i in range(1,len(data),2)]
    assert ids==h.gene.to_list()
    for g,label,i in zip(h.gene,h.label,range(1,len(data),2),strict=True):
        source=(data[i]+data[i+1]).split('\t')
        assert len(source)==13 and source[0]==g
        category=source[9]
        expected={'U+K3':'Convergent(K119ub + me3)','U+K2':'Convergent(K119ub + me2)',
                  'U':'DNMT3A viaH2AK119ub','K3':'DNMT3B viaH3K36me3','K2':'DNMT3A viaH3K36me2',
                  'unknown':'UnknownMechanism'}
        assert category==expected[label],(category,label)
    stats=[]
    groups={'all':d,'complete':passed,'hyper':h,**{k:g for k,g in h.groupby('label')}}
    for group,q in groups.items():
        n=q[['k119ub_fold','me2_fold','me3_fold']].isna().sum(axis=1)
        stats.append([group,len(q),q.hyper.sum(),q.complete.sum(),*(q[columns].notna().sum().to_list()),
                      n.eq(3).sum(),n.gt(0).sum(),q.me2_fdr.lt(.05).sum()])
    counts=pd.DataFrame(stats,columns=['group','genes','hyper','complete',*columns,'all_three_missing',
                                        'any_three_missing','me2_sig'])
    print(counts.to_string(index=False))
    tsv(counts,'legacy_6mark_support.tsv')
    for p in [paths[2],paths[-1]]: shutil.copy2(p,ROOT/'source'/p.name)
    scripts=[next(SRC.glob('section_'+k+'_*.R')) for k in ['38','39','40','41']]
    file_index([*paths,*scripts,BASE/'docs/PAPER_RESULTS_SYNTHESIS.md'],'legacy_marks_files.tsv')
if __name__=='__main__':main()
