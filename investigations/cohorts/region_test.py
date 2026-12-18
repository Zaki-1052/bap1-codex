# investigations/cohorts/region_test.py
"""Repeat the absolute 25 kb comparison by DNA batch, with and without the disputed K36 inputs."""
import os,sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
STUDY=HERE.parent/'contacts'
os.environ['CONTACTS']=str(STUDY)
os.environ['LAB_RS']=os.getenv('LAB_2','/data2/rs_256')
os.environ['CACHE_CONTACTS']=str(Path(os.environ['WORK'])/'retained/contacts')
os.environ['JOBLIB_MULTIPROCESSING']='0'
sys.path.insert(0,str(STUDY/'code'))
from rna_adjust import inputs, sets, STRUCT, PC, UK, K3, forecast_cv
from common import CACHE,OUT,AUTOS,np,pd
from sklearn.metrics import r2_score
from scipy.stats import spearmanr

def add_missing(d):
    # Reconstitute the archived ranks on the full clean panel before restricting to >=10 CpGs.
    root=Path(os.environ['WORK'])/'retained/regions/tiles'
    q=pd.read_parquet(CACHE/'axis25.parquet',use_threads=False)
    names=[f'adult_k36me2_{g}_main_{a}' for g in ['ctrl','mut'] for a in range(1,7)]
    v=np.zeros((len(q),12))
    for c,ix in q.groupby('chrom').indices.items():
        step=pd.read_parquet(root/(c+'.parquet'),columns=['start',*names],use_threads=False)
        start=q.start.to_numpy()[ix]
        rr=start[:,None]//1000+np.arange(25)
        assert np.array_equal(step.start.to_numpy()[rr[:,0]],start)
        v[ix]=step[names].to_numpy(float)[rr].mean(axis=1)
    ranks=pd.DataFrame(v).rank(axis=0,pct=True).to_numpy()*100
    chosen=q.ncg.ge(10)
    assert d[['chrom','start','end']].equals(q.loc[chosen,['chrom','start','end']].reset_index(drop=True))
    rows=[]
    for ids,label in [([0,1,2,4,5],'primary'),(list(range(6)),'all')]:
        wt=ranks[:,ids].mean(axis=1)[chosen]
        mut=ranks[:,[i+6 for i in ids]].mean(axis=1)[chosen]
        if label=='primary':
            np.testing.assert_allclose(mut-wt,d[K3],atol=1.e-7)
            np.testing.assert_allclose((mut+wt)/2,d.adult_k36me2_meanrank,atol=1.e-7)
        else:
            d=d.copy()
            d[K3]=mut-wt
            d['adult_k36me2_meanrank']=(mut+wt)/2
    return d

def main():
    d=inputs()
    old=pd.read_csv(OUT/'rna_adjust_gains.tsv',sep='\t')
    check=old[old.cohort.eq('all')]
    base,_=sets(d)
    all12=add_missing(d)
    targets={f'{name}_{term}':f'adult_{name}_{term}' for name in ['mc','hmc','total','fraction'] for term in ['response','batch1','batch2']}
    out=[];bychr=[]
    for name,x in [('five',d),('six',all12)]:
        for use in [True,False]:
            lab=dict(n_pairs=name,include_me3=use)
            full=base['base_RNA_P']
            def filtered(names):
                return [s for s in names if use or 'k36me3' not in s]
            design={'full':filtered(full),'no_RNA':filtered(STRUCT+[PC]),'no_RNA_no_PC':filtered(STRUCT)}
            omit=dict(H2Aub=UK,PC1=PC,K36me2=K3,H3K27ac='adult_ac_response',ATAC='adult_atac_response')
            for k,column in omit.items():
                assert column in full
                design[k]=filtered([v for v in full if v!=column])
            y=x[list(targets.values())].to_numpy(float)
            pred=forecast_cv(x,design,y)
            for k in list(omit)+['no_RNA','no_RNA_no_PC']:
                ref='no_RNA' if k=='no_RNA_no_PC' else 'full'
                dif=(pred[k]-y)**2-(pred[ref]-y)**2
                for j,label in enumerate(targets):
                    mark,term=label.split('_')
                    gain=dif[:,j].mean()/y[:,j].var()
                    q=r2_score(y[:,j],pred[ref][:,j])
                    assert np.isclose(q-r2_score(y[:,j],pred[k][:,j]),gain)
                    boosts=[]
                    fields=dict(**lab,metric=mark,batch=term,add=k,full=ref)
                    if term=='response' and use and name=='five' and k in ['H2Aub','PC1']:
                        prev='base_RNA_P_noU' if k=='H2Aub' else 'base_RNA'
                        val=check.query("outcome==@mark and model1==@prev and model2=='base_RNA_P'").delta_q2.item()
                        assert np.isclose(val,gain,atol=1.e-8),(fields,val,gain)
                    for c,ix in x.groupby('chrom').indices.items():
                        g=dif[ix,j].mean()/y[ix,j].var()
                        boosts.append(g)
                        bychr.append(dict(**fields,chrom=c,n=len(ix),increment=g))
                    out.append(dict(**fields,n=len(x),q2=q,increment=gain,positive=sum(v>0 for v in boosts),
                                    rho=spearmanr(x[omit[k]],y[:,j]).statistic if k in omit else np.nan))
            print('checked',lab,flush=True)
    a=pd.DataFrame(out)
    a.to_csv(HERE/'results/regional.tsv',sep='\t',index=False)
    pd.DataFrame(bychr).to_csv(HERE/'results/regional_chromosomes.tsv.gz',sep='\t',index=False)
    print(a.query("metric in ('total','fraction') and add in ('H2Aub','PC1','K36me2')").pivot(index=['metric','n_pairs','include_me3','add'],columns='batch',values='increment').round(4).to_string())
if __name__=='__main__':main()
