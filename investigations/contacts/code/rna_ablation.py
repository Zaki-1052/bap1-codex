# investigations/contacts/code/rna_ablation.py
"""Separate RNA abundance and RNA change from one another in the PC1 comparison."""
from common import *
from rna_adjust import inputs,sets,STRUCT,PC,UK,K3,EP
from axes import benchmark
from scipy.stats import spearmanr

def ablate(d):
    r=sets(d)[0]['RNA_all']
    # RNA measurement summaries that do not use the direction of the genotype effect.
    local_level=['cov_mean','cov_var','cov_log','cov_nonzero','cov_mean_sq','cov_size','cov_log_sq','cov_detected']
    local_delta=['cov_change','cov_logfold','cov_delta_activity','cov_fold_activity']
    near_level=['near_100_mean','near_500_mean']
    near_delta=['near_100_change','near_500_change','near_100_interaction','near_500_interaction']
    gene_level=[f'{g}_{k}' for g in ['wb','te'] for k in ['n','den','exp','distance','nearExp']]
    gene_delta=[f'{g}_{k}' for g in ['wb','te'] for k in ['delta','raw','mass','best','nearest','weighted']]
    levels=local_level+near_level+gene_level
    shifts=local_delta+near_delta+gene_delta
    assert set(levels+shifts)=={c for c in r if not c.startswith(('p12_','dev_'))}
    x={
       'local_level':local_level,'local_change':local_delta,
       'local_both':local_level+local_delta, 'adult_levels':levels,
       'adult_full':levels+shifts,
       'base':STRUCT,
       'base_local_level':STRUCT+local_level,
       'base_local':STRUCT+local_level+local_delta,
       'base_level':STRUCT+levels,'base_change':STRUCT+shifts,
       'base_adult':STRUCT+levels+shifts,'base_allRNA':STRUCT+r,
       'base_gene':STRUCT+gene_level+gene_delta,
       'base_near':STRUCT+near_level+near_delta,
       'base_prior':STRUCT+[c for c in r if c.startswith(('p12_','dev_'))]}
    more={k+'_PC':v+[PC] for k,v in x.items() if k.startswith('base')}
    terms={**x,**more}
    contrasts=[(k,k+'_PC') for k in x if k.startswith('base')]
    contrasts+= [('local_level','local_both'),('adult_levels','adult_full'),
        ('base','base_local_level'),('base_local_level','base_local'),('base','base_level'),
        ('base_level','base_adult'),('base','base_adult'),('base_adult','base_allRNA')]
    return terms,contrasts

def main():
    info()
    d=inputs()
    models,c=ablate(d)
    plots=[]; results=[]; tests=[]
    groups=[('all',d),('zero',d[d.cov_count.eq(0)]),('sparse',d[d.cov_count.between(1,99)]),
             ('moderate',d[d.cov_count.between(100,499)]),('active',d[d.cov_count>=500]),
             ('clean_gene',d[d.single.notna()]),('remote',d[d.clear_all_100]),('marked_AB',d[d.both&d.flip])]
    for label,q in groups:
        z,imp=benchmark(q,{'fraction':'adult_fraction_response','total':'adult_total_response','hmc':'adult_hmc_response'},models,c)
        results.append(z.assign(cohort=label))
        tests.append(imp.assign(cohort=label))
        print(label,len(q),z[z.outcome.eq('fraction')].q2.round(4).tolist())
        for col in ['cov_log','cov_change','wb_delta','wb_nearest','near_100_change','near_500_change',PC,UK,K3]:
            for k in ['adult_fraction_response','adult_total_response','adult_hmc_response',PC]:
                if q[col].nunique()>1: plots.append([label,col,k,len(q),spearmanr(q[col],q[k]).statistic])
    tsv(pd.concat(results),'rna_ablation_models.tsv')
    tsv(pd.concat(tests),'rna_ablation_gains.tsv')
    tsv(pd.DataFrame(plots,columns=['cohort','predictor','response','n','rho']),'rna_context_rank.tsv')

if __name__=='__main__': main()
