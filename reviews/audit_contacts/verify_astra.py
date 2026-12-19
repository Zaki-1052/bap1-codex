# reviews/audit_contacts/verify_astra.py
"""Independent selected calculation checks on retained analysis inputs, without reading analyst functions."""
from pathlib import Path
from itertools import combinations
import sys,os,hashlib
import pandas as pd
import numpy as np
import sklearn
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import Ridge
from sklearn.metrics import r2_score
from scipy.stats import t
import pyarrow as pa
pa.set_cpu_count(1)
pa.set_io_thread_count(1)
inv=Path(os.environ['RESEARCH'])/'investigations'
cache=Path(os.environ['WORK'])/'retained'
print(sys.version,pd.__version__,np.__version__,sklearn.__version__)
def source(path):
    with path.open('rb') as h: print(hashlib.file_digest(h,'sha256').hexdigest(),path)
    return path
def table(analysis,name):
    return pd.read_table(source(inv/analysis/'results'/name))
def groups(v):
    for name,weights in [('early',[-1,1,0,0]),('adult',[0,0,-1,1]),('control_dev',[-1,0,1,0]),('mutant_dev',[0,-1,0,1]),('interaction',[1,-1,-1,1])]:
        means=v.mean(axis=1)
        estimate=means@weights
        var=v.var(axis=1,ddof=1)/v.shape[1]*np.square(weights)
        df=var.sum()**2*(v.shape[1]-1)/np.square(var).sum()
        half=t.ppf(.975,df)*np.sqrt(var.sum())
        yield name,np.array([estimate,estimate-half,estimate+half])

def trans():
    # Sum one orientation of each chromosome pair. The statistic uses marginal contact counts.
    ref=table('nuclear','lab100_effects.tsv.gz')
    files=table('nuclear','lab100_sources.tsv').set_index('sample')
    assert files.index.is_unique and len(files)==12
    y=[]
    for stage in ['P13','adult']:
        for gt in ['ctrl','mut']:
            for i in range(1,4):
                s=f'{stage}_{gt}_M{i}'
                assert Path(files.loc[s,'file']).parent.name==stage and Path(files.loc[s,'file']).name.startswith(f'{gt}_M{i}.')
                f=source(cache/'nuclear/network/lab100'/(s+'.npz'))
                with np.load(f) as a:
                    j=list(a['names']).index('enh')
                    k=list(a['names']).index('all')
                    x=a['balanced']
                obs=expect=0.
                for u,v in combinations(range(19),2):
                    obs+=x[u,v,j,j]
                    expect+=x[u,v,k,j]*x[u,v,j,k]/x[u,v,k,k]
                y.append(np.log2(obs/expect))
    z=ref[(ref.scale=='balanced')&(ref.metric=='preference')&(ref.contrast=='enh_to_enh')].set_index('test')
    for key,vals in groups(np.array(y).reshape(4,3)):
        pct=100*(2**vals-1)
        np.testing.assert_allclose(pct,z.loc[key,['percent','percent_lo','percent_hi']].to_numpy(float),atol=1e-8)
        print('enhancer trans preference percent',key,pct)

def cis():
    data=table('architecture','matched_samples.tsv')
    ref=table('architecture','matched_effects.tsv')
    for assay in ['hmc','mc','pc']:
        d=data[(data.assay==assay)&(data.match=='mid')&(data['mode']=='value')].sort_values('column')
        z=ref[(ref.assay==assay)&(ref.match=='mid')&(ref['mode']=='value')].set_index('contrast')
        np.testing.assert_array_equal(d.column,np.arange(len(d)))
        assert (z.n_pairs==213).all()
        for name,vals in groups((d.gain-d.loss).to_numpy().reshape(4,-1)):
            key={'control_dev':'controlAge','mutant_dev':'mutAge'}.get(name,name)
            np.testing.assert_allclose(vals,z.loc[key,['estimate','lo','hi']].to_numpy(float),atol=1e-8)
            print('213 pairs',assay,key,vals)
    d=table('long_genes','lab100_libraries.tsv.gz')
    ref=table('long_genes','lab100_contrasts.tsv.gz')
    q=d[(d.design=='external')&(d.age=='adult')]
    assert q.groupby('metric')['sample'].nunique().equals(q.groupby('metric').size())
    for assay in ['enh','gene','enh_gene','mc','hmc','exons','TE']:
        m=q[q.metric.eq(assay)]
        # Nuisance categories balanced across genotypes for these contrasts.
        means=(m.group1-m.group0).groupby(m.genotype).mean()
        r=ref[(ref.design=='external')&(ref.age=='adult')&ref.metric.eq(assay)].iloc[0]
        assert r.n1==65 and r.n0==33
        print('long genes',assay,means[1]-means[0],r.estimate)
        np.testing.assert_allclose(means[1]-means[0],r.estimate,atol=1e-8)

def ridge():
    features=table('contacts','rna_adjust_variables.tsv')
    score=table('contacts','rna_adjust_models.tsv')
    cache_dir=cache/'contacts'
    d=pd.read_parquet(source(cache_dir/'axis25.parquet'),use_threads=False)
    d=d[d.ncg.ge(10)].reset_index(drop=True)
    r=pd.read_parquet(source(cache_dir/'rna25.parquet'),use_threads=False)
    keys=['chrom','start','end']
    assert d[keys].equals(r[keys]) and len(r)==87797
    r['cov_delta_activity']=r.cov_change*r.cov_mean
    r['cov_mean_sq']=r.cov_mean**2
    r['cov_fold_activity']=r.cov_logfold*r.cov_log
    r['cov_log_sq']=r.cov_log**2
    r['cov_size']=np.log1p(r.cov_count)
    r['cov_detected']=r.cov_count.gt(0).astype(int)
    target=['adult_fraction_response','adult_total_response']
    x=d.merge(r,on=keys,validate='1:1')
    y=x[target].to_numpy(float)
    q=score[(score.cohort=='all')].set_index(['model','outcome'])
    for model in ['base','base_P','base_RNA','base_RNA_P','base_RNA_P_noU']:
        names=features.loc[features.model.eq(model),'feature']
        assert not set(names)&set(target) and names.is_unique
        arr=x[names].to_numpy(float)
        yhat=np.full_like(y,np.nan)
        for chrom in x.chrom.unique():
            hold=x.chrom.eq(chrom).to_numpy()
            s=StandardScaler().fit(arr[~hold])
            fit=Ridge(alpha=.02*(~hold).sum(),solver='cholesky').fit(s.transform(arr[~hold]),y[~hold])
            yhat[hold]=fit.predict(s.transform(arr[hold]))
        for j,k in enumerate(['fraction','total']):
            stat=r2_score(y[:,j],yhat[:,j])
            print('held-out Q2',model,k,stat)
            np.testing.assert_allclose(stat,q.loc[(model,k),'q2'],atol=1e-8)
for stage in [trans,cis,ridge]:stage()
print('PASS')
