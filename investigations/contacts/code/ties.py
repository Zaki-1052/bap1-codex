# investigations/contacts/code/ties.py
"""Quantify threshold effects of equal PC scores split by floating-point arithmetic."""
from common import *
from axes import cohort,grid
from scipy.stats import spearmanr

def main():
    info()
    g=grid(cohort())
    short=pd.read_csv(OUT/'axis25_minimal.tsv.gz',sep='\t')
    d=g[short.columns].copy()
    # Round-trip precision for readers who need the original order within ties.
    p=OUT/'axis25_exact.tsv.gz'
    d.to_csv(p,sep='\t',index=False,float_format='%.17g',compression={'method':'gzip','mtime':0})
    x=pd.read_csv(p,sep='\t',float_precision='round_trip')
    for k in d:
        assert np.array_equal(d[k],x[k]),k
    for k in ['uq','pq','chrom','start','end','ncg']:
        assert d[k].equals(short[k])
    info_rows=[];panels=[]
    for spec,raw in [('source',d),('export',short),('tied',d.assign(PC=d.PC.round(8),U=d.U.round(8)))]:
        u=pd.qcut(raw.U,5,labels=False)+1
        pc=pd.qcut(raw.PC,5,labels=False)+1
        if spec=='source':
            assert np.array_equal(u,d.uq) and np.array_equal(pc,d.pq)
        val=d.assign(uq=u,pq=pc)
        new=val.groupby(['uq','pq'])[['mc','hmc','total','fraction']].mean()
        new['n']=val.groupby(['uq','pq']).size()
        if spec=='source': baseline=new.copy()
        diff=new-baseline
        info_rows.append([spec,len(d),raw.U.nunique(),raw.PC.nunique(),(u!=d.uq).sum(),(pc!=d.pq).sum(),
             spearmanr(raw.PC,raw.fraction).statistic,spearmanr(raw.U,raw.total).statistic,
             *diff.abs().max().to_list()])
        panels.append(new.reset_index().assign(method=spec))
    tab=pd.DataFrame(info_rows,columns=['method','n','distinct_U','distinct_PC','reassigned_U','reassigned_PC',
               'rho_PC_share','rho_U_sum','largest_mc','largest_hmc','largest_sum','largest_share','largest_n'])
    tsv(tab,'threshold_sensitivity.tsv');tsv(pd.concat(panels),'threshold_grid.tsv')
    print(tab.to_string(index=False))
if __name__=='__main__':main()
