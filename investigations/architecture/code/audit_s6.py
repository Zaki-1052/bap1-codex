# investigations/architecture/code/audit_s6.py
"""Do the reported statistics in Tan S6 correspond to the displayed counts?"""
from common import *
from scipy.stats import chi2_contingency,chi2,spearmanr
def main():
    x=pd.read_parquet(W/'s6.parquet',use_threads=False)
    y=x.iloc[:,6:21].to_numpy()
    n=x.iloc[:,21:36].to_numpy()
    p=x.iloc[:,36:].to_numpy()
    for j in range(15):
        prefix=x.columns[6+j].removesuffix(' with boundary')
        assert prefix+' total'==x.columns[21+j] and prefix+' boundary probability'==x.columns[36+j]
    np.testing.assert_allclose(y/n,p,atol=1.e-12)
    target=x['chi-squared'].to_numpy()
    frac=y.sum(1)/n.sum(1)
    assert frac.min()>0 and frac.max()<1
    expected=n*frac[:,None]
    calc=((y-expected)**2/(expected*(1-frac[:,None]))).sum(1)
    assert np.isclose(calc[0],chi2_contingency(np.stack([y[0],n[0]-y[0]])).statistic)
    print('first rows',np.c_[target,calc][:10])
    print('sort target?',np.all(np.diff(target)<=0))
    print('same rows',np.isclose(calc,target,rtol=1e-8).sum(),'rank r',spearmanr(target,calc))
    print('ranges',np.quantile(calc,[0,.1,.5,.9,1]),np.quantile(target,[0,.1,.5,.9,1]))
    print('sorted match',np.isclose(np.sort(calc),np.sort(target),rtol=1e-8).sum())
    print('ratio range',np.quantile(np.sort(calc)/np.sort(target),[0,.1,.5,.9,1]))
    print('raw p > .001',np.sum(chi2.sf(calc,14)>.001))
    # Check how the numeric order of the remaining columns behaves.
    for label,ix in [('raw',np.arange(len(x))),('coordinate',np.lexsort([x.iloc[:,1],x.iloc[:,0]]))]:
        print(label,'adjacent count profiles',np.corrcoef(p[ix[:-1]].ravel(),p[ix[1:]].ravel())[0,1])
    write(x.iloc[:,:6].assign(recomputed=calc,p_raw=chi2.sf(calc,14)),'boundary_audit.tsv.gz')
if __name__=='__main__':main()
