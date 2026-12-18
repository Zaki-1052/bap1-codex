# investigations/contacts/code/relabel.py
"""Assess whether broad correlation is sensitive to assay labels or baseline polarization."""
from common import *
from axes import cohort,UK,PC,K3
from trans_models import trans_summary
from multi25 import metadata
from scipy.stats import rankdata
from itertools import combinations, product
import pyarrow as pa
pa.set_cpu_count(1);pa.set_io_thread_count(1)
TARGET=['total','fraction','hmc','mc']

def rank_corr(a,b):
    # Pearson product on ranks, column by column. All rows have the same support.
    def norm(x):
        y=rankdata(x,axis=0)
        y=y-y.mean(axis=0)
        return y/np.sqrt((y*y).sum(axis=0))
    return norm(a).T@norm(b)

def within(z,base):
    # Pooled reference is genotype-blind. Center columns within joint bins of
    # their pooled level and the two ages' pooled PC1; preserve differences inside.
    arr=pd.DataFrame(z)
    bins=[pd.qcut(v,q,labels=False,duplicates='drop') for v,q in base]
    return (arr-arr.groupby(bins).transform('mean')).to_numpy()

def evaluate(d,x,tag,mode,summaries,checks):
    n=x.shape[1]//2
    y=d[['adult_'+k+'_response' for k in TARGET]].to_numpy()
    assert np.isfinite(y).all() and np.isfinite(x).all()
    if mode=='within':
        base=[(d.P13_meanpc.to_numpy(),8),(d.adult_meanpc.to_numpy(),8),(x.mean(axis=1),8)]
        x=within(x,base); y=within(y,base)
    elif mode=='rank': x=rankdata(x,axis=0)/len(x)
    elif mode!='raw': raise ValueError(mode)
    # Enumerate one member of each sign-reversed pair, count both for absolute comparisons.
    labels=[g for g in combinations(range(n*2),n) if 0 in g]
    contrasts=np.array([[1. if i not in g else -1. for i in range(2*n)] for g in labels])/n
    out=[]
    for j in range(0,len(labels),16): out.append(rank_corr(x@contrasts[j:j+16].T,y))
    allr=np.concatenate(out,axis=0)
    pairs=[(i,j) for i,j in product(range(n),range(n,2*n))]
    r=rank_corr(np.column_stack([x[:,j]-x[:,i] for i,j in pairs]),y)
    for k,measurement in enumerate(TARGET):
        actual=allr[0,k]
        rank=2*int(np.sum(np.abs(allr[:,k])>=abs(actual)-1.e-8))
        summaries.append([tag,mode,len(d),measurement,actual,len(labels)*2,rank,
             r[:,k].min(),r[:,k].max(),int(np.sum(r[:,k]>0)),len(pairs)])
        checks.extend([tag,mode,measurement,i+1,j+1-n,v] for (i,j),v in zip(pairs,r[:,k],strict=True))

def test_evoc(d,raw,md):
    records=[]
    x=d[[UK,PC,K3,'P13_change']].to_numpy()
    for mark in TARGET:
        sub=md[md.stage.eq('adult')&md.mark.eq(mark)].sort_values(['batch','sex','condition'])
        assert sub.groupby(['sex','batch']).size().eq(2).all()
        vals=raw[sub.track].to_numpy().reshape(len(d),4,2)
        contrasts=vals[:,:,1]-vals[:,:,0]
        np.testing.assert_allclose(contrasts.mean(axis=1)*100,d[f'adult_{mark}_response'],atol=1.e-8)
        choices=np.array(list(product([1.,-1.],repeat=4)))
        rhos=rank_corr(x,contrasts@choices.T)
        pairs=rank_corr(x,contrasts)
        for k,signal in enumerate(['H2AK119ub','PC1','H3K36me2','early_PC1']):
            actual=rhos[k,0]
            rank=int(np.sum(np.abs(rhos[k])>=abs(actual)-1.e-8))
            records.append([mark,signal,len(d),actual,rank,len(choices),*pairs[k]])
    out=pd.DataFrame(records,columns=['outcome','predictor','n','rho','n_abs_ge','permutations','F1','M1','F2','M2'])
    tsv(out,'evoc_relabel.tsv')
    print(out.round(3).to_string(index=False))

def main():
    info()
    d=cohort()
    raw=pd.read_parquet(CACHE/'multi25.parquet',use_threads=False).query('clean and ncg>=10').reset_index(drop=True)
    assert raw.start.equals(d.start) and raw.chrom.equals(d.chrom)
    tracks,ev,md=metadata()
    test_evoc(d,raw,md)
    records=[];runs=[]
    for mark in ['ub','k36me2']:
        m=tracks.loc[tracks.stage.eq('adult')&tracks.mark.eq(mark)].sort_values(['condition','replicate'])
        dat=raw[m.track].rank(pct=True).to_numpy()*100
        expected=d[f'adult_{mark}_response'].to_numpy()
        n=len(m)//2
        # These ranks use the 87,797 eligible bins. Prior ranks used all clean bins.
        assert np.corrcoef(dat[:,n:].mean(axis=1)-dat[:,:n].mean(axis=1),expected)[0,1]>.999
        for mode in ['raw','within']: evaluate(d,dat,mark,mode,records,runs)
    for age in AGES:
        p=raw[[f'{age}_{s}' for s in SAMPLES]].to_numpy()
        for mode in ['raw','within','rank']: evaluate(d,p,f'PC1_{age}',mode,records,runs)
    v=trans_summary()
    for age in AGES:
        for metric in ['raw_early_ac','balanced_early_ac','raw_AoverB','raw_coding_tss']:
            u=v[[f'{age}_{s}_{metric}' for s in SAMPLES]].to_numpy()
            for mode in ['raw','within','rank']: evaluate(v,u,f'{metric}_{age}',mode,records,runs)
    table=pd.DataFrame(records,columns=['assay','mode','n','outcome','rho','permutations','n_abs_ge','r_min','r_max','positive','pairs'])
    print(table[table.outcome.eq('fraction')].round(3).to_string(index=False))
    tsv(table,'assay_relabel.tsv')
    tsv(pd.DataFrame(runs,columns=['assay','mode','outcome','control','mutant','rho']),'assay_pairs.tsv')
if __name__=='__main__': main()
