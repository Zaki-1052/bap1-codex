# investigations/architecture/code/timing.py
"""Can early changes predict adult 5hmCG beyond adult PC1 and chromatin?"""
from conditional import *
from scipy.stats import spearmanr

def fit(d,a,e,ok,pcs):
    ch=d.chrom.to_numpy()[ok]
    ZZ={'sequence':np.column_stack([np.log(d.cpg),d.n100,d.n25]),
        'normal':np.column_stack([a.mature,a.neonatal,a.aged,d.raw_B14+d.raw_B56,
                                   d.raw_F14+d.raw_F56,d.raw_Astm,d.raw_MLIm,d.raw_PC2m,d.raw_Oligm]),
        'base_hic':np.column_stack([e[k][j] for k in ['pc','u10_near','trans_near'] for j in ['base','P12avg']]),
        'P12_CG':np.column_stack([e[k][j] for k in ['hmc','mc'] for j in ['P12avg','P13']]),
        'P12_hist':np.column_stack([e[k][j] for k in ['ac','ub','me3'] for j in ['P12avg','P13']]),
        'adult_hist':np.column_stack([e[k][j] for k in ['ac','ub','me3','atac','k36me2','k36me3'] for j in ['base','adult']]),
        'RNA':np.column_stack([e[k][j] for k in ['RNA_sum','RNA_sub'] for j in ['base','adult']]),
        'young':e['pc']['P13'],'adult':e['pc']['adult'],'range':e['u10_near']['P13'],
        'trans':e['transAB']['P13'],'range_adult':e['u10_near']['adult'],'trans_adult':e['transAB']['adult']}
    specs={'no_other':['sequence'],'static':['sequence','normal','base_hic'],
           'P12':['sequence','normal','P12_CG','P12_hist'],'adult':['sequence','normal','base_hic','adult_hist','RNA']}
    specs['combined']=specs['adult']+['P12_CG','P12_hist']
    yy={k:e[k]['adult'][ok] for k in ['hmc','fraction','total','RNA_sum']}
    cid=pd.get_dummies(ch,dtype=float).to_numpy()
    count=cid.shape[1]
    boot=np.random.default_rng(1271).multinomial(count,np.repeat(1/count,count),4000)
    rows=[];check=pd.DataFrame(yy,index=d.index[ok])
    for target,y in yy.items():
        for key,baseline in specs.items():
            if 'RNA' in baseline and target=='RNA_sum':continue
            loss={}
            for name,add in [('baseline',[]),('young',['young']),('adult',['adult']),('both',['young','adult']),
                             ('young_all',['young','range','trans']),('adult_all',['adult','range_adult','trans_adult']),
                             ('both_all',['young','adult','range','trans','range_adult','trans_adult'])]:
                X=np.column_stack([ZZ[k] for k in baseline+add])[ok]
                pred=crosspred(y,X,ch,'ridge',25)
                loss[name]=(y-pred)**2
                check[target+'_'+key+'_'+name]=pred
            ss=(y-y.mean())**2
            for L,H in [('baseline','young'),('baseline','adult'),('baseline','young_all'),
                        ('adult','both'),('young','both'),('adult_all','both_all')]:
                imp=loss[L]-loss[H]
                q=1-loss[H].sum()/ss.sum()
                clu=cid.T@imp
                ci=np.quantile((boot@clu)/(boot@(cid.T@ss)),[.025,.975])
                rows.append([target,key,L,H,q,imp.sum()/ss.sum(),*ci,(clu>0).sum()])
    write(check.reset_index(),'timing_predictions.tsv.gz')
    return pd.DataFrame(rows,columns=['target','background','without','with','Q2','gain','chr_lo','chr_hi','n_better'])
def run():
    d,a,e,M,b=features()
    ok=np.isfinite(e['hmc']['adult'])
    p=[]
    for ki in ['pc','transAB','u10_near','RNA_gene','hmc','fraction','total','ac','me3','ub']:
        for stage in ['P13','adult']:
            for kj in ['pc','transAB','u10_near','RNA_gene','hmc','fraction','total','ac','me3','ub','RNA_sum']:
                x=e[ki][stage]; y=e[kj]['adult']; fine=np.isfinite(x)&np.isfinite(y)
                p.append([ki,stage,kj,fine.sum(),np.mean(z(x[fine])*z(y[fine])),rho(x[fine],y[fine])])
    write(pd.DataFrame(p,columns=['assay','time','adult_assay','bins','r','rho']),'cross_time.tsv')
    out=fit(d,a,e,ok,b)
    write(out,'timing.tsv')
    print(out.query("target=='hmc' and without in ['baseline','adult']").round(4).to_string(index=False))
if __name__=='__main__':run()
