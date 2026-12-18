# investigations/contacts/code/trans_rna.py
"""Evaluate RNA and trans contact preference jointly on 100 kb bins."""
from common import *
from axes import benchmark,forecast_cv,PC
from rna_adjust import inputs,sets,HISTORY,EP
from trans_models import trans_summary,KEY,METRICS,genotype_labels
from scipy.stats import spearmanr

def prepare():
    d=inputs()
    d['b100']=d.start//100000
    features=sets(d)[0]
    rna=features['RNA_all']
    current=list(dict.fromkeys(HISTORY+[PC]))
    y=['adult_fraction_response','adult_total_response','full_fraction','full_total']
    d.loc[d.full_n.lt(10),['full_fraction','full_total']]=np.nan
    grp=d.groupby(KEY)
    z=grp[current+rna+y].mean()
    z=z.join(grp.size().rename('n')).join(grp['full_fraction'].count().rename('n_mask'))
    z=z[z.n>=3].reset_index()
    p=trans_summary()
    extra=[k for k in p if k not in z]+KEY
    z=z.merge(p[extra],on=KEY,validate='one_to_one')
    assert p[KEY].equals(z[KEY])
    for k in current+y[:2]:
        if k in p: np.testing.assert_allclose(p[k],z[k])
    print(len(z),len(z[z.n_mask>=3]),'available')
    return z,current,rna

def models(d,current,rna):
    results=[];changes=[];perms=[];estimates=[]
    for metric in METRICS:
        m=[]
        for stage in AGES:
            q=d[[f'{stage}_{s}_{metric}' for s in SAMPLES]].to_numpy()
            d[f'{stage}_mean']=q.mean(axis=1);m.append(f'{stage}_mean')
            d[f'{stage}_shift']=q[:,3:].mean(axis=1)-q[:,:3].mean(axis=1)
        base=[k for k in current if k not in [EP,PC]]+m
        e,a=['P13_shift','adult_shift']
        f={'both_PC':base+[EP,PC],'before_RNA':base+[EP,PC,e,a],
           'base':base+rna,'PC':base+rna+[EP,PC],'trans':base+rna+[e,a],
           'joint':base+rna+[EP,PC,e,a],'no_E_PC':base+rna+[PC,e,a],'no_A_PC':base+rna+[EP,e,a],
           'no_E_trans':base+rna+[EP,PC,a],'no_A_trans':base+rna+[EP,PC,e]}
        tests=[('both_PC','before_RNA'),('base','PC'),('base','trans'),('PC','joint'),('trans','joint'),
               ('before_RNA','joint'),('no_E_PC','joint'),('no_A_PC','joint'),('no_E_trans','joint'),('no_A_trans','joint')]
        for label,q in [('all',d),('masked',d[d.n_mask>=3])]:
            targets={t:'adult_'+t+'_response' if label=='all' else 'full_'+t for t in ['fraction','total']}
            s,g=benchmark(q,targets,f,tests)
            results.append(s.assign(cohort=label,metric=metric));changes.append(g.assign(cohort=label,metric=metric))
        # Test how much of each 100 kb preference association with 5hmC share remains
        # after predicting both from PC1, levels, marks and nuclear RNA out of chromosome.
        sub=d.copy()
        age_cols=[f'{t}_{s}_{metric}' for t in AGES for s in SAMPLES]
        target=['adult_fraction_response','adult_total_response']
        y=sub[target+age_cols].to_numpy()
        residuals=forecast_cv(sub,{k:f[k] for k in ['PC','both_PC']},y)
        for key,pred in residuals.items():
            matrix=y-pred
            for j,stage in enumerate(AGES):
                x,labels=genotype_labels(matrix[:,2+6*j:8+6*j])
                for k,name in enumerate(target):
                    rs=pd.DataFrame(np.column_stack([matrix[:,k],x])).corr(method='spearman').iloc[0,1:].to_numpy()
                    count=(np.abs(rs)>=abs(rs[0])-1.e-8).sum()
                    perms.append([metric,key,stage,name,len(d),rs[0],int(count),len(rs),rs.min(),rs.max()])
                    estimates.extend([[metric,key,stage,name,'_'.join(str(z) for z in group),val] for group,val in zip(labels,rs)])
        print(metric,'complete')
    scores=pd.concat(results); gains=pd.concat(changes)
    tsv(scores,'trans_RNA_models.tsv');tsv(gains,'trans_RNA_improvement.tsv')
    tsv(pd.DataFrame(estimates,columns=['metric','model','stage','outcome','control_indices','rho']),'trans_RNA_perms.tsv')
    r=pd.DataFrame(perms,columns=['metric','model','stage','outcome','n','resid_rho','n_ge','n_perms','smallest','largest'])
    tsv(r,'trans_RNA_residual.tsv')
    print(gains[(gains.cohort=='all')&(gains.outcome=='fraction')&(gains.model2=='joint')].pivot(index='metric',columns='model1',values='delta_q2').round(4))
    print(r[r.outcome.eq('adult_fraction_response')].round(4).to_string(index=False))
if __name__=='__main__':
    info()
    d,current,rna=prepare()
    models(d,current,rna)
