# investigations/contacts/code/age_models.py
"""Test links across ages and the role of preliminary A/B placement versus changes."""
from common import *
from axes import cohort, ADJUST, BASE, UK, K3, PC, SEQ, forecast_cv, benchmark
from multi25 import metadata
from scipy.stats import spearmanr
from itertools import combinations
import pyarrow as pa
pa.set_cpu_count(1);pa.set_io_thread_count(1)
EP='P13_change'
EC=['P12_'+a+'_response' for a in ['ac','me3','ub']]
EARLY=['log_nref','log_islands_bp','log_genes_bp','log_ntss','P13_meanpc',
       'P12_ac_meanrank','P12_me3_meanrank','P12_ub_meanrank']
CURRENT=ADJUST+[UK,K3]+EC
EARLY_DNA=[f'P12_{s}_{k}' for k in ['response','pooled'] for s in ['fraction','total']]
CG=['total','fraction','mc','hmc']
def all_models():
    models={
        'early_static':EARLY,
        'early_local':EARLY+EC,
        'early_map':EARLY+EC+[EP],
        'early_DNA':EARLY+EC+EARLY_DNA,
        'early_DNA_map':EARLY+EC+EARLY_DNA+[EP],
        'early_PC1':[EP],
        'adult_PC1':[PC],
        'both_PC1':[EP,PC],
        'current':CURRENT,
        'current_early':CURRENT+[EP],
        'current_adult':CURRENT+[PC],
        'current_both':CURRENT+[EP,PC]}
    for m in ['current','current_early','current_adult','current_both']:
        models[m+'_history']=models[m]+EARLY_DNA
    contrasts=[('early_static','early_local'),('early_local','early_map'),
        ('early_DNA','early_DNA_map'),('early_map','early_DNA_map'),
        ('early_PC1','both_PC1'),('adult_PC1','both_PC1'),
        ('current','current_early'),('current','current_adult'),
        ('current_early','current_both'),('current_adult','current_both'),
        ('current_early_history','current_both_history'),('current_adult_history','current_both_history')]
    return models,contrasts
def ind_test(d):
    records=[]
    for i in [1,2]:
        j=3-i
        predictors=CURRENT+EARLY_DNA+['adult_total_control'+str(j),'adult_fraction_control'+str(j)]
        sets={'early':predictors+[EP],'adult':predictors+[PC],'both':predictors+[EP,PC]}
        _,dd=benchmark(d,{t:f'adult_{t}_batch{i}' for t in CG},sets,[('early','both'),('adult','both')])
        records.append(dd.assign(test_batch=i,control_batch=j))
    test=pd.concat(records)
    print('Independent adult methylation controls',test.round(4).to_string(index=False))
    tsv(test,'age_independent_baseline.tsv')

def matched(d):
    # Condition on coarse two-age location without using adult methylation to form groups.
    pe=pd.qcut(d.P13_meanpc,10,labels=False)
    pa=pd.qcut(d.adult_meanpc,10,labels=False)
    nref=pd.qcut(d.nref,5,labels=False)
    cols=[EP,PC,'adult_fraction_response','adult_hmc_response','adult_total_response',UK]
    rows=[]
    for nm,design in [('age_by_age_PC1',[pe,pa]),('PC1_and_CpG',[pe,pa,nref]),
                      ('PC1_CpG_and_chr',[pe,pa,nref,d.chrom])]:
        counts=d.groupby(design).start.transform('size')
        x=d[cols]-d[cols].groupby(design).transform('mean')
        x=x[counts>=10]
        print(nm,len(x))
        mat=x.corr(method='spearman')
        for key in [EP,PC,UK]:
            rows.append([nm,len(x),key,*mat.loc[key].to_list()])
    z=pd.DataFrame(rows,columns=['stratification','n','x',*cols])
    tsv(z,'age_pc1_stratified.tsv')
    print(z.round(4).to_string(index=False))

def direct(d):
    raw=pd.read_parquet(CACHE/'multi25.parquet',use_threads=False).query('clean and ncg>=10').reset_index(drop=True)
    assert raw.start.equals(d.start) and raw.chrom.equals(d.chrom)
    rows=[]
    for age in AGES:
        vals=raw[[f'{age}_{s}' for s in SAMPLES]].to_numpy()
        for i,controls in enumerate(combinations(range(6),3)):
            mutants=sorted(set(range(6))-set(controls))
            shift=vals[:,mutants].mean(axis=1)-vals[:,list(controls)].mean(axis=1)
            for y in ['adult_hmc_response','adult_fraction_response','adult_total_response']:
                rows.append([age,y,'_'.join(map(str,controls)),i==0,spearmanr(d[y],shift).statistic])
    perm=pd.DataFrame(rows,columns=['stage','y','ctrl_ix','observed','rho'])
    tsv(perm,'age_pc1_relabel.tsv')
    print(perm.groupby(['stage','y']).agg(observed=('rho','first'),lo=('rho','min'),hi=('rho','max')).round(3))
    binned=pd.DataFrame({'early':pd.qcut(d[EP],5,labels=False)+1,'adult':pd.qcut(d[PC],5,labels=False)+1})
    binned['y']=d.adult_fraction_response
    binned['total']=d.adult_total_response
    binned['hmc']=d.adult_hmc_response
    binned['mc']=d.adult_mc_response
    binned['early_shift']=d[EP]
    binned['adult_shift']=d[PC]
    binned['early_ctrl']=d.P13_ctrl
    binned['adult_ctrl']=d.adult_ctrl
    tbl=binned.groupby(['early','adult']).agg(n=('y','size'),**{k:(k,'mean') for k in binned.columns[2:]}).reset_index()
    print(tbl.round(3).to_string(index=False));tsv(tbl,'age_pc1_grid.tsv')

def main():
    info(); d=cohort()
    models,nest=all_models()
    targets={k:'adult_'+k+'_response' for k in CG}
    print('early-late pairwise correlations',d[[PC,EP]].corr(method='spearman'))
    direct(d); matched(d)
    tabs=[];deltas=[]
    for label,q in [('all',d),('genic',d[d.genes_bp>0]),('intergenic',d[d.genes_bp==0]),
                    ('persistent_me3',d[d.both]),('marked_AB',d[d.both&d.flip]),
                    ('never_me3',d[d.never]),('unmarked_AB',d[d.never&d.flip]),
                    ('non_switch',d[~d.flip])]:
        tab,compare=benchmark(q,targets,models,nest)
        tabs.append(tab.assign(cohort=label));deltas.append(compare.assign(cohort=label))
        if label in ['all','marked_AB']:
            print(label,tab.pivot(index='model',columns='outcome',values='q2').round(4).to_string())
    tsv(pd.concat(tabs),'age_models.tsv');tsv(pd.concat(deltas),'age_model_gains.tsv')
    ind_test(d)
if __name__=='__main__': main()
