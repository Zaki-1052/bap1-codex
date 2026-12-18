# investigations/contacts/code/partner_chromatin.py
"""Assess equidistant partner similarity for adult histones and non-CG measurements."""
from common import *
from partner_covariance import pairs,summaries,standardize
from axes import forecast_cv,PC,UK,K3
from k36_context import CORE,K0,U0
from rna_adjust import sets,HISTORY
from mirror import BANDS
import pyarrow as pa
pa.set_cpu_count(1);pa.set_io_thread_count(1)

def panels(d):
    data={}
    for c in ['CAC','CC','CTC']:
        for pilot in ['emseq','wgbs']:
            data[c+'_'+pilot]=d[['all_'+c+'_diff',pilot+'_'+c]].to_numpy()
    for k,source in [('H2AK119ub','ub'),('H3K36me2','k36me2'),('H3K27me3','me3')]:
        data[k]=d[['adult_'+source+'_half0','adult_'+source+'_half1']].to_numpy()
    columns=sets(d)[0]['RNA_all']
    recipe={'RNA':columns,'chromatin':HISTORY+[PC]+CORE,
            'combined':HISTORY+[PC]+CORE+columns}
    out={('raw',name):v for name,v in data.items()}
    for k,v in data.items():
        if k.startswith('H'):continue
        ok=np.isfinite(v).all(axis=1)
        residuals=forecast_cv(d.loc[ok],recipe,v[ok])
        for key,estimate in residuals.items():
            y=np.full_like(v,np.nan)
            y[ok]=v[ok]-estimate
            out[key,k]=y
    return out

def estimates(raw):
    rng=np.random.default_rng(2729)
    rows=[]
    for (key,k,name),g in raw.groupby(['distance','adjust','outcome']):
        assert len(g)==19
        data=g[['win','mae_saved','var_center','var_preferred','var_other','cov_preferred','cov_other']].to_numpy()
        n=g.anchors.to_numpy()
        draws=rng.multinomial(19,np.ones(19)/19,size=2500)*n[None,:]
        boot=draws@data/draws.sum(axis=1)[:,None]
        main=np.average(data,axis=0,weights=n)
        sub=standardize(main)
        ci=np.quantile(standardize(boot)[:,2],[.025,.975])
        bounds=np.quantile(boot[:,0],[.025,.975])
        rows.append([key,k,name,g.triples.sum(),n.sum(),main[0],*bounds,main[1],*sub,*ci,(g.cov_preferred>g.cov_other).sum()])
    z=pd.DataFrame(rows,columns=['distance','adjust','outcome','triples','anchors','win','win_low','win_high','mae_saved',
                   'scaled_preferred','scaled_other','scaled_gain','r_preferred','r_other','relative_sd','gain_low','gain_high','chrom_positive'])
    print(z[(z.distance=='all')].round(4).to_string(index=False))
    tsv(z,'partner_chromatin.tsv')

def main():
    info()
    d=pd.read_parquet(CACHE/'context25.parquet',use_threads=False)
    v=panels(d)
    stats=[]
    for c,q in d.groupby('chrom',sort=False):
        i,j,k,dist=pairs(q,c)
        use=[('all',np.ones(len(dist),bool)),('short',dist<=20),('long',dist>20)]
        for (adjust,name),values in v.items():
            eligible=np.isfinite(values).all(axis=1)
            good=eligible[i]&eligible[j]&eligible[k]
            for tag,test in use:
                valid=test&good
                x=i[valid]
                n=np.bincount(x)
                used=(n>0).sum()
                w=(1/n[x]/used)[:,None]
                stats.append([tag,adjust,name,c,len(x),used,*summaries(values,x,j[valid],k[valid],w)])
        print(c,len(stats))
    z=pd.DataFrame(stats,columns=['distance','adjust','outcome','chrom','triples','anchors','win','mae_saved',
                                 'var_center','var_preferred','var_other','cov_preferred','cov_other'])
    tsv(z,'partner_chromatin_by_chr.tsv.gz')
    estimates(z)
if __name__=='__main__':main()
