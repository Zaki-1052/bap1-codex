# investigations/noncg/code/pilot_quantify.py
"""Distribute core observations and compare CA and CAC profiles across assays."""
from pathlib import Path
import os
import numpy as np
import pandas as pd
import h5py
from scipy.stats import spearmanr
from pilot_regions import AUT,OUT,TRACKS,WORK,LABELS,ZONES,sha256

METHODS=['emseq','wgbs']
SIDS=['ctrl_3139','ctrl_3200','mut_3201','mut_3391']
CLASSES={'CAC':['CAC'],'CAother':['CAA','CAG','CAT'],'CA':['CAA','CAC','CAG','CAT'],
         'CC':['CCA','CCC','CCG','CCT'],'CT':['CTA','CTC','CTG','CTT'],
         'CY':[c for c in LABELS if c[1] in 'CT'],'CH':LABELS}
CTX={**CLASSES,**{x:[x] for x in LABELS}}
assert list(TRACKS)==[a+'_'+b for a in METHODS for b in SIDS]
def load():
    df=pd.read_csv(OUT/'pilot_regions.tsv.gz',sep='\t',low_memory=False)
    assert np.array_equal(df.index,df.row)
    return df

def extract_counts(d,zone):
    n=np.zeros((len(d),len(TRACKS),len(LABELS)),dtype=np.int32)
    m=np.zeros_like(n,dtype=np.float64)
    for chrom in AUT:
        with h5py.File(WORK/f'{chrom}.h5','r') as f:
            assert list(f.attrs['labels'])==LABELS
            rows=f['row'][:]
            assert (d.chr.to_numpy()[rows]==chrom).all()
            for i,sample in enumerate(TRACKS):
                n[rows,i,:]=f[f'{sample}/n/{zone}'][:]
                m[rows,i,:]=f[f'{sample}/m/{zone}'][:]
    assert (n>=0).all() and (m>=-1e-7).all() and (m<=n+1e-7).all()
    return n,m

def row_sum(a,ctx):
    cols=[LABELS.index(c) for c in CTX[ctx]]
    if len(cols)==1:return a[...,cols[0]]
    if len(cols)==len(LABELS):return a.sum(axis=-1)
    return sum(a[...,i] for i in cols)

def rate(n,m):
    return np.divide(m*100,n,out=np.full(n.shape,np.nan),where=n>0)

def method_delta(values):
    if values.shape[-1]!=8: raise ValueError('Eight sample columns expected')
    return np.stack([values[...,i+2:i+4].mean(axis=-1)-values[...,i:i+2].mean(axis=-1) for i in (0,4)],axis=-1)

def package_core(d,n,m):
    # Package all observed counts and fractional sums for all 12 sequence contexts.
    # CH sites are conversion calls, taken as a site average. No coverage weighting is possible.
    with h5py.File(OUT/'pilot_core.h5','w') as f:
        f.attrs['contexts']=LABELS
        f.attrs['track_names']=list(TRACKS)
        f.attrs['source_regions_sha256']=sha256(OUT/'pilot_regions.tsv.gz')
        f['row']=d.row.to_numpy()
        f.create_dataset('n',data=n,compression='gzip',compression_opts=3,shuffle=True)
        f.create_dataset('m',data=m,compression='gzip',compression_opts=3,shuffle=True)
    # Convenient smaller table explicitly keyed by coordinates and sample.
    mask=d.feature.isin(['gene','K119ub','GST401','GSTbroad'])
    fields={}
    for ctx in ['CAC','CA','CY','CH']:
        x=row_sum(n[mask],ctx)
        y=row_sum(m[mask],ctx)
        r=rate(x,y)
        for i,name in enumerate(TRACKS):
            fields[f'{name}_{ctx}_n']=x[:,i]
            fields[f'{name}_{ctx}_sum']=y[:,i]
    core=pd.concat([d.loc[mask,['row','chr','start','end','feature','group','gene_id','gene_name','Fold','FDR','n_gene','cre','black']].reset_index(drop=True),pd.DataFrame(fields)],axis=1)
    core.to_parquet(os.environ['RAW']+'/pilot_core.parquet',index=False,compression='zstd')
    print('Wrote core counts',n.shape,len(core))

def read_core(indices=None):
    with h5py.File(OUT/'pilot_core.h5','r') as f:
        assert list(f.attrs['track_names'])==list(TRACKS) and list(f.attrs['contexts'])==LABELS
        if indices is None:return f['n'][:],f['m'][:]
        # Most subsets comprise contiguous rows from one feature type.
        idx=np.asarray(indices,dtype=int)
        lo,hi=idx.min(),idx.max()+1
        return f['n'][lo:hi][idx-lo],f['m'][lo:hi][idx-lo]

def attach_data(d):
    gene=pd.read_csv(OUT/'deep_gene.tsv.gz',sep='\t')
    use=['gene_id','gene_length','analysis','CA_d_raw','CA_d_ols_lambda','CA_edger_logFC','CA_edger_fdr','CA_d_quantile','CA_ctrl','CA_mut','CH_edger_logFC','CH_edger_fdr','CY_d_raw','excess_d_raw']
    dg=d.loc[d.feature=='gene'].merge(gene[use],on='gene_id',validate='one_to_one',how='left')
    assert dg.analysis.notna().all() and (dg.gene_length==dg.width).all()
    return dg

def gene_sets(dg):
    primary=dg.analysis
    out={}
    for label,cond in [('eligible',primary),('long',primary&(dg.width>=50000)),('long_clean',primary&(dg.width>=50000)&(dg.n_same==0)&~dg.black),
                       ('short',primary&(dg.width<10000)),('mid',primary&(dg.width>=10000)&(dg.width<50000))]:
        ids=dg.loc[cond,'row']
        for col in ['CA_d_raw','CA_edger_logFC','CA_d_quantile','excess_d_raw','CH_edger_logFC']:
            value=dg.loc[cond,col]
            q=pd.qcut(value,q=10,labels=False)
            for j in range(10):
                out[('gene',label+'_'+col,str(j+1))]=ids.loc[q==j].to_numpy()
        for ctx in ['CH','CA']:
            for g,sign in [('up',1),('down',-1),('invariant',0)]:
                sig=dg[ctx+'_edger_fdr']<.05
                f=~sig if sign==0 else (sig & (sign*dg[ctx+'_edger_logFC']>0))
                out[('gene',label+'_'+ctx+'_edge_sig',g)]=ids.loc[f.loc[ids.index]].to_numpy()
    return out

def peak_sets(d):
    sets={}
    for mark,t in d.loc[(d.feature!='gene')&~d.cre].groupby('feature'):
        parts={'all': t.row.notna(),'genic':t.n_gene>=1,'outside':t.n_gene==0,'clean':(~t.black_100k&~t.cre_100k&~t.near_edge&(t.n_same==0))}
        if mark in ['K119ub','GST401','GSTbroad']:
            parts.update({'small':t.width<1000,'medium':(t.width>=1000)&(t.width<3000),'large':t.width>=3000})
        if mark in ['GST401','GSTbroad']:
            parts.update({'gainUb':t.ub_up>0,'lossUb':t.ub_down>0,'noUb':(t.ub_up+t.ub_down+t.ub_invariant)==0})
        if mark=='K119ub':
            parts.update({'gainGST':t.GST401_up>0,'lossGST':t.GST401_down>0,'noDiffGST':(t.GST401_up+t.GST401_down)==0,
                          'lossAc':t.K27ac_down>0,'gainAc':t.K27ac_up>0,'noDiffAc':(t.K27ac_up+t.K27ac_down)==0})
        for part,mask in parts.items():
            for g,s in t.loc[mask].groupby('group'):
                sets[(mark,part,g)]=s.row.to_numpy()
    return sets

def tabulate(d,n,m,groups,zone,full=False):
    records=[]
    for (feature,subset,group),idx in groups.items():
        if not len(idx): continue
        if zone=='summit1' and feature in ['K119ub_P12','gene','GSTbroad','GST401']: continue
        if not full and feature=='gene' and subset not in ['long_CA_d_raw','long_clean_CA_d_raw','eligible_CA_d_raw']: continue
        x=n[idx]
        y=m[idx]
        tn=x.sum(axis=0)
        sm=y.sum(axis=0)
        contexts=CTX if full and subset in ['all','long_CA_d_raw','eligible_CA_d_raw'] else {c:CTX[c] for c in ['CA','CAC','CAother','CY']}
        for ctx in contexts:
            nn=row_sum(tn,ctx)
            mm=row_sum(sm,ctx)
            rr=rate(nn,mm)
            for j,s in enumerate(TRACKS):
                records.append(dict(feature=feature,subset=subset,group=group,zone=zone,context=ctx,n_interval=len(idx),sample=s,
                                    n_site=nn[j],sum_frac=mm[j],pct=rr[j]))
    return pd.DataFrame(records)

def compare(df):
    idcols=['feature','subset','group','zone','context','n_interval']
    tab=df.pivot(index=idcols,columns='sample',values='pct').reindex(columns=list(TRACKS))
    tab['emseq_delta'],tab['wgbs_delta']=method_delta(tab.to_numpy()).T
    return tab.reset_index()

def individual(dg,n,m):
    idx=dg.row.to_numpy()
    a,b=n[idx],m[idx]
    rates={}
    results=[]
    for ctx in ['CA','CAC','CAother','CY','CC','CT','CH']:
        x=row_sum(a,ctx)
        y=row_sum(b,ctx)
        r=rate(x,y)
        delta=method_delta(r)
        for t,method in enumerate(METHODS):
            sub=x[:,4*t:4*t+4]
            rates[f'{method}_{ctx}_min_n']=sub.min(1)
            rates[f'{method}_{ctx}_delta']=delta[:,t]
            for name,sel in [('eligible',dg.analysis),('long',dg.analysis&(dg.width>=50000)),
                             ('long_clean',dg.analysis&(dg.width>=50000)&(dg.n_same==0)&~dg.black),
                             ('mid',dg.analysis&(dg.width>=10000)&(dg.width<50000)),('short',dg.analysis&(dg.width<10000))]:
                keep=sel.to_numpy()&np.isfinite(delta[:,t])
                for key in ['CA_d_raw','CA_edger_logFC','CA_d_quantile','CH_edger_logFC','CY_d_raw','excess_d_raw']:
                    z=dg.loc[keep,key].to_numpy()
                    q=delta[keep,t]
                    results.append(dict(context=ctx,method=method,subset=name,selection=key,n=int(keep.sum()),n_available=int(sel.sum()),
                                        median_min_n=np.median(sub[keep].min(1)),pearson=np.corrcoef(z,q)[0,1],rho=spearmanr(z,q).statistic,
                                        beta=np.polyfit(z,q,1)[0],mean_delta=q.mean(),median_delta=np.median(q)))
    pd.concat([dg.reset_index(drop=True),pd.DataFrame(rates)],axis=1).to_csv(OUT/'pilot_genes.tsv.gz',sep='\t',na_rep='NA',index=False,float_format='%.10g')
    corr=pd.DataFrame(results)
    corr.to_csv(OUT/'pilot_gene_correlations.tsv',sep='\t',index=False,float_format='%.10g')
    print(corr.loc[(corr.selection=='CA_d_raw')&corr.subset.isin(['eligible','long','long_clean'])].to_string(index=False))

if __name__=='__main__':
    d=load()
    dg=attach_data(d)
    groups={**gene_sets(dg),**peak_sets(d)}
    all_tabs=[]
    for zone in ZONES:
        print('Processing',zone,flush=True)
        n,m=extract_counts(d,zone)
        if zone=='core':
            package_core(d,n,m)
            individual(dg,n,m)
        all_tabs.append(tabulate(d,n,m,groups,zone,full=zone=='core'))
        if zone=='core':
            extra_n,extra_m=extract_counts(d,'left1bp')
            kp={key:value for key,value in groups.items() if key[0]=='K119ub'}
            all_tabs.append(tabulate(d,n+extra_n,m+extra_m,kp,'core_left1',full=False))
            del extra_n,extra_m
        del n,m
    summary=pd.concat(all_tabs,ignore_index=True)
    summary.to_csv(OUT/'pilot_group_rates.tsv.gz',sep='\t',index=False,na_rep='NA',float_format='%.10g')
    c=compare(summary)
    c.to_csv(OUT/'pilot_group_deltas.tsv.gz',sep='\t',index=False,na_rep='NA',float_format='%.10g')
    print(c.loc[c.subset.isin(['all','long_CA_d_raw'])&c.zone.eq('core')&c.context.isin(['CA','CAC','CY']),['feature','subset','group','context','n_interval','emseq_delta','wgbs_delta']].to_string(index=False))
