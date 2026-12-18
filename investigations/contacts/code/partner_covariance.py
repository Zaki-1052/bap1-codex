# investigations/contacts/code/partner_covariance.py
"""Compare equidistant partner covariance without rewarding low marginal dispersion."""
from common import *
from axes import forecast_cv
from rna_adjust import inputs, sets
from rna_ablation import ablate
from partner_choice import methylation_data
from mirror import file25, BANDS
from age_models import EARLY, EC, EP
from itertools import product
import pyarrow as pa

pa.set_cpu_count(1); pa.set_io_thread_count(1)

def measures(d):
    value=methylation_data(d)
    fields=['fraction_b1','fraction_b2','total_b1','total_b2']
    y=value[fields].to_numpy()
    models=sets(d)[0]
    extra=ablate(d)[0]
    baseline={'early_state':EARLY,'early':EARLY+EC+[EP],'RNA':models['RNA_all'],
              'chromatin':models['base_P'],'chromatin_RNA_levels':extra['base_level_PC'],
              'chromatin_RNA':models['base_RNA_P'],'all':models['history_RNA_P']}
    predictions=forecast_cv(d,baseline,y)
    residual={'unadjusted':y,'sex_interaction':value[['null'+s for s in fields]].to_numpy()}
    residual.update({k:y-v for k,v in predictions.items()})
    # As a direct RNA comparison use non-overlapping sets of age- and sex-balanced animals.
    lib=pd.read_csv(OUT/'rna_bin_logcpm.tsv.gz',sep='\t')
    assert lib[['chrom','start']].equals(d[['chrom','start']])
    pair=[]
    for group in [[1,3,5],[2,4,6,7]]:
        c=lib[[f'RNAseqLateCtrl{j}' for j in group]].mean(axis=1)
        m=lib[[f'RNAseqLateMut{j}' for j in group]].mean(axis=1)
        pair.append(m-c)
    rna=np.array(pair).T
    np.testing.assert_allclose(np.average(rna,axis=1,weights=[3,4]),d.cov_change,atol=1.e-8)
    cases={(k,mark):v[:,i:i+2] for k,v in residual.items() for i,mark in [(0,'fraction'),(2,'total')]}
    cases['unadjusted','RNA']=rna
    return cases

def pairs(q,c):
    # Independent implementation of the earlier per-distance comparison.
    with np.load(file25('P13','ice',c)) as z:
        assert z['samples'].tolist()==SAMPLES
        a=z['observed_expected'][:,:,:3].mean(axis=2)
    n=len(a)
    pos=q.start.to_numpy()//25000
    valid=np.full(n,-1,dtype=int)
    valid[pos]=q.index.to_numpy()
    records=[]
    for offset in range(4,81):
        i=np.arange(offset,n-offset)
        use=(valid[i]>=0)&(valid[i+offset]>=0)&(valid[i-offset]>=0)
        x=i[use]
        left=a[x-offset,offset-1]; right=a[x,offset-1]
        keep=(np.isfinite(left)&np.isfinite(right)&(left!=right)&
              (np.maximum(left,right)>=2.*np.maximum(np.minimum(left,right),1.e-7)))
        x=x[keep]
        preferred=np.where(right[keep]>left[keep],offset,-offset)
        records.append(np.column_stack([valid[x],valid[x+preferred],valid[x-preferred],np.full(len(x),offset)]))
    return np.concatenate(records).T

def summaries(v,i,j,k,w):
    a=v[i]
    b=v[j,::-1]
    c=v[k,::-1]
    win=.5+.5*np.sign(np.abs(a-c)-np.abs(a-b))
    loss=np.abs(a-c)-np.abs(a-b)
    mean_win=np.sum(win*w)/2.
    mae=np.sum(loss*w)/2.
    # Remove chromosome means separately by batch, then average paired cross-products.
    a=a-(a*w).sum(axis=0)
    b=b-(b*w).sum(axis=0)
    c=c-(c*w).sum(axis=0)
    var0=.5*np.sum(a*a*w)
    var1=.5*np.sum(b*b*w)
    var2=.5*np.sum(c*c*w)
    cov1=.5*np.sum(a*b*w)
    cov2=.5*np.sum(a*c*w)
    return [mean_win,mae,var0,var1,var2,cov1,cov2]

def standardize(tab):
    z=tab.T
    denom=np.sqrt(z[2]*(z[3]+z[4])*.5)
    return np.array([z[5]/denom,z[6]/denom,(z[5]-z[6])/denom,
                     z[5]/np.sqrt(z[2]*z[3]),z[6]/np.sqrt(z[2]*z[4]),np.sqrt(z[3]/z[4])]).T

def aggregate(raw):
    rng=np.random.default_rng(18750)
    rows=[]
    for (subset,adjust,outcome),g in raw.groupby(['subset','adjustment','outcome']):
        n=g.anchors.to_numpy()
        assert g.chrom.is_unique and len(g)==19
        data=g[['win','mae_saved','var0','var1','var2','cov1','cov2']].to_numpy()
        average=np.average(data,axis=0,weights=n)
        estimates=standardize(average)
        w=rng.multinomial(len(g),np.ones(len(g))/len(g),size=3000)*n[None,:]
        boot=w@data/w.sum(axis=1)[:,None]
        lo,hi=np.quantile(standardize(boot)[:,2],[.025,.975])
        rows.append([subset,adjust,outcome,len(g),g.triples.sum(),n.sum(),*average,*estimates,lo,hi,
                     np.sum(g.cov1>g.cov2)])
    frame=pd.DataFrame(rows,columns=['subset','adjustment','outcome','chromosomes','triples','anchors',
          'win','mae_saved','var_center','var_preferred','var_other','cov_preferred','cov_other',
          'scaled_preferred','scaled_other','scaled_gain','r_preferred','r_other','relative_sd',
          'gain_low','gain_high','chrom_positive'])
    original=pd.read_csv(OUT/'choice_P13_ice_ctrl.tsv',sep='\t')
    for measure,sub,adjust in product(['fraction','total'],frame.subset.unique(),['unadjusted','sex_interaction']):
        x=frame[(frame.outcome==measure)&(frame.adjustment==adjust)&(frame.subset==sub)].iloc[0]
        m=('null' if adjust=='sex_interaction' else '')+measure
        y=original[(original.outcome==m)&(original.subset==sub)].iloc[0]
        assert x.anchors==y.anchors and x.triples==y.triples
        np.testing.assert_allclose([x.win,x.mae_saved],[y.win_fraction,y.mae_saved],atol=1.e-9)
    print(frame[frame.subset=='twofold'].round(4).to_string(index=False))
    tsv(frame,'partner_covariance.tsv')

def main():
    info()
    d=inputs()
    metrics=measures(d)
    rows=[]
    for c,q in d.groupby('chrom',sort=False):
        i,j,k,dist=pairs(q,c)
        for subset,select in [('twofold',np.ones(len(i),dtype=bool))]+[
              ('twofold_'+name,(dist>=a)&(dist<=b)) for name,(a,b) in BANDS.items()]:
            x=i[select]; y=j[select]; z=k[select]
            n=np.bincount(x,minlength=len(d))
            used=np.sum(n>0)
            w=(1./n[x]/used)[:,None]
            np.testing.assert_allclose(w.sum(),1.)
            for (adjust,outcome),v in metrics.items():
                stats=summaries(v,x,y,z,w)
                rows.append([c,subset,adjust,outcome,len(x),used,*stats])
        print(c,len(i))
    frame=pd.DataFrame(rows,columns=['chrom','subset','adjustment','outcome','triples','anchors',
                                    'win','mae_saved','var0','var1','var2','cov1','cov2'])
    tsv(frame,'partner_covariance_chrom.tsv.gz')
    aggregate(frame)
if __name__=='__main__': main()
