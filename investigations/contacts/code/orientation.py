# investigations/contacts/code/orientation.py
"""Compare gene-body and mirrored upstream promoter contacts at equal separation."""
from common import *
from contact_data import load_oe,OFFSETS
from prediction import paths,predict,compare,metrics
from itertools import combinations
from scipy.stats import spearmanr
from scipy.ndimage import minimum_filter1d
import pyarrow as pa
pa.set_cpu_count(1);pa.set_io_thread_count(1)

def joined():
    d=paths()
    additions=[]
    for group,variant in [('inside','intragenic'),('outside','extragenic')]:
        f=paths(variant=variant)
        assert f.index.equals(d.index)
        q=f[[c for c in f if c.startswith('linear_reg_')]].add_prefix(group+'_')
        additions.append(q)
    x=pd.concat([d,*additions],axis=1)
    x=x.loc[x.audit_primary]
    baseline=['local','linear']
    parts=['inside','outside']
    both=['pref','dyn']
    models={'base':baseline,'pref':baseline+['pref'],'both':baseline+both,'split':baseline+parts,
          'split_preference':baseline+parts+['pref'],'split_both':baseline+parts+both,
          'body':baseline+parts+['body'],'full':baseline+parts+['body']+both}
    tests=[('base','split'),('base','pref'),('base','both'),('split','split_preference'),
           ('split','split_both'),('split','body'),('body','full')]
    records=[];fits=[]
    for phase in ['full','reserved']:
        estimate,_=predict(x,phase,models=models)
        m=metrics(estimate,models)
        gain,_=compare(estimate,tests)
        records.append(gain.assign(phase=phase))
        fits.append(m.assign(phase=phase))
    tsv(pd.concat(records),'orientation_split_gain.tsv');tsv(pd.concat(fits),'orientation_split_model.tsv')
    print(pd.concat(records).round(5).to_string(index=False))

def mirrored(genes,bins,method,width):
    a=load_oe('adult',method,width)
    offsets=np.arange(4,201)
    assert np.array_equal(OFFSETS[200+offsets],offsets)
    frames=[]
    for chrom,q in genes.groupby('chrom'):
        b=bins[bins.chrom==chrom]
        ci=q.tbin.to_numpy()[:,None]
        direction=np.where(q.strand.eq('+'),1,-1)[:,None]
        n,m=ci+direction*offsets,ci-direction*offsets
        ix=q.index.to_numpy()[:,None]
        forward=a[ix,200+direction*offsets,:].astype(float)
        reverse=a[ix,200-direction*offsets,:].astype(float)
        half=width//2
        inside=((n-half)*RES>=q.start.to_numpy()[:,None])&((n+1+half)*RES<=q.end.to_numpy()[:,None])
        eligible=inside&np.isfinite(forward[:,:,0])&np.isfinite(reverse[:,:,0])
        quiet=b.reg_n.eq(0)&b.prom_n.eq(0)&b.tss_free
        allowed=minimum_filter1d(quiet.astype(int).to_numpy(),size=width,mode='constant',cval=0)>0
        paired=eligible&allowed[n.clip(0,len(b)-1)]&allowed[m.clip(0,len(b)-1)]
        assert np.all(((n>=0)&(n<len(b))&(m>=0)&(m<len(b)))[eligible])
        assert np.all((np.abs(m-ci)==np.abs(n-ci))[eligible])
        for name,mask in [('all',eligible),('quiet',paired),
                          ('quiet_noTSSshare',paired&~q.coding_tss_shared.to_numpy()[:,None])]:
            count=mask.sum(axis=1)
            use=count>=3
            den=np.maximum(1,count[:,None])
            z=q.loc[use,['name','chrom','strand','length','adult_lfc','adult_mean','adult_padj']].copy()
            z['valid_distances']=count[use]
            u,v=[(np.where(mask[:,:,None],arr,0.).sum(axis=1)/den)[use] for arr in [forward,reverse]]
            z['definition']=name
            per=np.log2((u+.2)/(v+.2))
            z['mean_ratio']=per.mean(axis=1)
            z['mean_inside']=u.mean(axis=1)
            z['mean_upstream']=v.mean(axis=1)
            z['inside_shift']=np.log2(u[:,3:].mean(axis=1)+.2)-np.log2(u[:,:3].mean(axis=1)+.2)
            z['outside_shift']=np.log2(v[:,3:].mean(axis=1)+.2)-np.log2(v[:,:3].mean(axis=1)+.2)
            z['ratio_shift']=per[:,3:].mean(axis=1)-per[:,:3].mean(axis=1)
            for i,label in enumerate(SAMPLES): z[label]=per[:,i]
            frames.append(z)
    return pd.concat(frames,ignore_index=True)

def analyze(data,method,width):
    out=[]; effects=[]
    for name,q in data.groupby('definition'):
        for group,test in [('all',q),('forward',q[q.strand=='+']),('reverse',q[q.strand=='-']),('long',q[q.length>=150000])]:
            a=test[SAMPLES].to_numpy()
            y=test.adult_lfc.to_numpy()
            labels=np.array([[1 if i not in c else -1 for i in range(6)] for c in combinations(range(6),3)])/3
            d=a@labels.T
            np.testing.assert_allclose(d[:,0],test.ratio_shift,atol=1.e-8)
            perm=pd.DataFrame(np.column_stack([y,d])).corr(method='spearman').to_numpy()[0,1:]
            ranks=[spearmanr(test[v],y).statistic for v in ['inside_shift','outside_shift','ratio_shift']]
            pref=test.mean_ratio
            out.append([method,width,name,group,len(test),test.valid_distances.sum(),test.valid_distances.median(),
                 test.mean_inside.mean(),test.mean_upstream.mean(),pref.mean(),(pref>0.).sum(),
                 spearmanr(pref,test.adult_mean).statistic,*ranks,(np.abs(perm)>=abs(perm[0])-1.e-9).sum()])
            if group!='all': continue
            groups=pd.qcut(test.adult_lfc,5,labels=False)+1
            for j in [1,2,3,4,5]:
                v=test[groups==j]
                for s in SAMPLES:
                    effects.append([method,width,name,j,s,len(v),v.adult_lfc.mean(),v[s].mean()])
    return out,effects

def main():
    info()
    joined()
    bins=pd.read_parquet(CACHE/'bins.parquet',use_threads=False)
    v=pd.read_parquet(CACHE/'annotated_genes.parquet',use_threads=False)
    genes=v[v.primary&v.gene_clean&v.length.ge(50_000)]
    rows=[]; effects=[]
    for scheme,width in [('ice',3),('vc',3),('raw',3),('ice',1)]:
        d=mirrored(genes,bins,scheme,width)
        results,libs=analyze(d,scheme,width)
        rows.extend(results);effects.extend(libs)
        if scheme=='ice' and width==3: tsv(d,'orientation_genes.tsv.gz')
    tab=pd.DataFrame(rows,columns=['scheme','width','definition','cohort','genes','offsets','median_offsets','body','upstream',
            'mean_log_ratio','prefer_body','rho_expression','rho_inside','rho_outside','rho_change','n_ge_of_20'])
    tsv(tab,'orientation_summary.tsv')
    tsv(pd.DataFrame(effects,columns=['scheme','width','definition','quintile','sample','n','mean_lfc','log_ratio']),
        'orientation_by_sample.tsv')
    print(tab[(tab.scheme=='ice')&(tab.width==3)].round(4).to_string(index=False))
if __name__=='__main__': main()
