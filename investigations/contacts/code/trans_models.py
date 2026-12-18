# investigations/contacts/code/trans_models.py
"""Do early trans associations add information beyond compartment and local chromatin?"""
from common import *
from trans_contacts import OUTPUT,KEY
from age_models import EARLY, EC, CURRENT, EARLY_DNA, EP, PC, CG
from axes import cohort, benchmark, UK, K3
from itertools import combinations, product
from scipy.stats import spearmanr, rankdata
import pyarrow as pa
pa.set_cpu_count(1);pa.set_io_thread_count(1)
METRICS=['balanced_AoverB','balanced_activeoverdepleted','balanced_early_ac','balanced_coding_tss',
         'raw_early_ac','raw_coding_tss','raw_AoverB','raw_activeoverdepleted']
def trans_summary():
    d=cohort()
    d['b100']=d.start//100000
    columns=list(dict.fromkeys(EARLY+EC+CURRENT+EARLY_DNA+[EP,PC,'adult_ctrl','P13_ctrl',
                      *[f'adult_{k}_response' for k in CG]]))
    agg=d.groupby(KEY)
    z=agg[columns].mean().join(agg.size().rename('n')).reset_index()
    z=z.loc[z.n>=3].copy()
    for src in ['replicates','pure_early']:
        x=pd.read_parquet(OUTPUT/f'{src}.parquet',use_threads=False)
        z=z.merge(x,on=KEY,validate='one_to_one')
    print('100 kb bins',len(z))
    return z

def genotype_labels(x):
    # All splits for each age. Duplicate negative contrasts must be tied in absolute tests.
    labels=list(combinations(range(6),3))
    signed=[]
    for ctrl in labels:
        v=np.array([1 if i not in ctrl else -1 for i in range(6)],float)/3
        signed.append(v)
    return x@np.array(signed).T,labels

def inspect(d):
    ycols=[f'adult_{k}_response' for k in CG]
    rna=d[ycols].to_numpy()
    yr=rankdata(rna,axis=0)
    events=[];variation=[]
    for age in AGES:
        for method in METRICS:
            x=d[[f'{age}_{s}_{method}' for s in SAMPLES]].to_numpy()
            curves,labels=genotype_labels(x)
            rhos=np.corrcoef(np.column_stack([rankdata(curves,axis=0),yr]).T)[:20,20:]
            for j,k in enumerate(CG):
                actual=rhos[0,j]
                count=(np.abs(rhos[:,j])>=abs(actual)-1.e-10).sum()
                events.append([age,method,k,len(d),actual,count])
            for i,j in product(range(3),range(3,6)):
                a=x[:,j]-x[:,i]
                r=np.corrcoef(np.column_stack([rankdata(a),yr]).T)[0,1:]
                variation.append([age,method,SAMPLES[i],SAMPLES[j],*r])
            d[f'd_{age}_{method}']=curves[:,0]
            d[f'm_{age}_{method}']=x.mean(axis=1)
    tab=pd.DataFrame(events,columns=['age','contact_measure','outcome','bins','rho','n_abs_ge_of_20'])
    trials=pd.DataFrame(variation,columns=['age','contact_measure','control','mutant',*CG])
    print(tab[tab.outcome.eq('fraction')].round(4).to_string(index=False))
    print(trials.groupby(['age','contact_measure']).fraction.agg(['min','max']).round(3))
    tsv(tab,'trans_axis_relabel.tsv');tsv(trials,'trans_axis_pairs.tsv')
    compact=d[KEY+['n',PC,EP,UK,K3,*ycols]+[x for x in d if x.startswith(('d_','m_'))]]
    tsv(compact,'trans_axis_bins.tsv.gz')
    return d.copy()

def test_models(d):
    out=[];pairs=[]
    mapping={k:'adult_'+k+'_response' for k in CG}
    for metric in METRICS:
        e=f'd_P13_{metric}'; a=f'd_adult_{metric}';m=[f'm_{age}_{metric}' for age in AGES]
        s=EARLY+EC+EARLY_DNA+[EP,m[0]]
        c=CURRENT+EARLY_DNA+[EP,PC,*m]
        models={'early_trans':[e],'adult_trans':[a],'both':[e,a],
                'early_base':s,'early_plus':s+[e],
                'full':c,'full_E':c+[e],'full_A':c+[a],'full_both':c+[e,a]}
        comp=[('early_trans','both'),('adult_trans','both'),('early_base','early_plus'),
              ('full','full_E'),('full','full_A'),('full','full_both'),('full_E','full_both'),('full_A','full_both')]
        tab,gains=benchmark(d,mapping,models,comp)
        out.append(tab.assign(method=metric));pairs.append(gains.assign(method=metric))
    out=pd.concat(out)
    print(out[out.outcome.eq('fraction')].pivot(index='method',columns='model',values='q2').round(4).to_string())
    tsv(out,'trans_axis_models.tsv');tsv(pd.concat(pairs),'trans_axis_improvement.tsv')

if __name__=='__main__':
    info()
    d=inspect(trans_summary())
    test_models(d)
