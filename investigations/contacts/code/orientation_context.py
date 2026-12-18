# investigations/contacts/code/orientation_context.py
"""Assess how much RNA information remains in the gene-body direction after adjustment."""
from common import *
from axes import benchmark,forecast_cv
from prediction import paths,columns
from multi25 import CORE,metadata
from scipy.stats import spearmanr

def profiles():
    source=paths()
    a=pd.read_parquet(CORE/'regions/genes_body.parquet',use_threads=False)
    gene=a[['name','ensembl','start','end','chrom','ncg','nref']].rename(columns={'ensembl':'Ensembl_ID'}).copy()
    tr,ev,md=metadata()
    for mark in ['k36me2','k36me3','ub','ac','me3','atac','gst']:
        q=tr[tr.mark.eq(mark)&tr.stage.eq('adult')].sort_values(['condition','replicate'])
        x=a[q.track].rank(pct=True).to_numpy()
        c,m=np.split(x,2,axis=1)
        gene['rank_'+mark]=x.mean(axis=1)
        gene['delta_'+mark]=(m-c).mean(axis=1)
    for m in ['mc','hmc']:
        q=ev[ev.stage.eq('adult')].sort_values(['condition','batch','sex'])
        x=a[[f'{lab}_{m}' for lab in q.sample_id]].to_numpy(dtype=float)
        c,u=np.split(x,2,axis=1)
        gene['dna_'+m]=x.mean(axis=1)*100.
        gene['dna_shift_'+m]=(u-c).mean(axis=1)*100.
    y=gene.merge(source,on=['name','Ensembl_ID','chrom','start','end'],how='inner',validate='one_to_one')
    return y[y.ncg>=10]

def main():
    info()
    d=profiles()
    obs=pd.read_csv(OUT/'orientation_genes.tsv.gz',sep='\t')
    resp=[];stats=[];assoc=[]
    for label,q in obs.groupby('definition'):
        x=q.merge(d.drop(columns=['adult_lfc','adult_mean','adult_padj','strand','length']),
                    on=['chrom','name'],how='inner',validate='one_to_one')
        print(label,len(q),len(x))
        x['log_count']=np.log1p(x.adult_mean)
        x['log_distances']=np.log1p(x.valid_distances)
        x['log_ncg']=np.log1p(x.ncg)
        x['log_nref']=np.log1p(x.nref)
        base=['log_count','log_distances','log_ncg','log_nref','local_length','mean_ratio']
        promoter=base+columns(x,['local','linear'])
        local=list(dict.fromkeys(promoter))
        body=local+columns(x,['body','domain'])
        chrom=body+columns(x,['rank','delta'])
        dna=chrom+columns(x,['dna'])
        models={'annotation':base,'promoter':local,'body':body,'chromatin':chrom,'DNA':dna}
        terms={**models,**{k+'_contact':v+['ratio_shift'] for k,v in models.items()}}
        nests=[(k,k+'_contact') for k in models]
        tab,c=benchmark(x,{'adult':'adult_lfc'},terms,nests)
        resp.append(tab.assign(selection=label));stats.append(c.assign(selection=label))
        yy=x[['ratio_shift','adult_lfc']].to_numpy()
        cv=forecast_cv(x,models,yy)
        for k in cv:
            z=yy-cv[k]
            assoc.append([label,k,len(x),spearmanr(*yy.T).statistic,spearmanr(*z.T).statistic,
                         np.corrcoef(z.T)[0,1]])
    result=pd.concat(stats)
    corr=pd.DataFrame(assoc,columns=['selection','model','genes','rho','resid_rho','partial_r'])
    print(result.round(5).to_string(index=False));print(corr.round(5).to_string(index=False))
    tsv(result,'orientation_adjust_gains.tsv');tsv(corr,'orientation_adjust_residual.tsv')
    tsv(pd.concat(resp),'orientation_adjust_models.tsv')
if __name__=='__main__':main()
