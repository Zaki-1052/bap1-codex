# investigations/noncg/code/deep.py
"""Rebuild EM-seq regional observations for every library and three sequence classes."""
from pathlib import Path
import hashlib
import os
import pandas as pd
import numpy as np
import yaml
import scipy.stats as st

OUT = Path(os.environ['DEST']) / 'results'
EM = Path(os.environ['EM'])
REPOS = Path(os.environ['REPOS'])
INPUTS = []
AUT = [f'chr{n}' for n in range(1,20)]
SAMPLES = [f'{g}_{sex}{rep}' for g in ['ctrl','mut'] for sex in ['M','F'] for rep in ['1','2']]
GENE_COLS = ['gene_name','gene_id','chr','start','end','strand','gene_type','gene_length']
COUNTS = ['n_ch_sites','total_coverage','meth_reads']

def record_input(path):
    path=Path(path)
    with path.open('rb') as f:
        INPUTS.append(dict(path=str(path),size=path.stat().st_size,sha256=hashlib.file_digest(f,'sha256').hexdigest()))
    return path

def get_idxstat(f):
    a = pd.read_csv(record_input(f),sep='\t',names=['chr','length','mapped','unmapped']).set_index('chr')
    out = dict(total_mapped=a.mapped.sum(),mapped_Y=a.at['chrY','mapped'],mapped_X=a.at['chrX','mapped'])
    out.update({f'{chrom}_{stat}': a.at[chrom,stat] for chrom in ['phage_lambda','plasmid_puc19c','phage_Xp12','phage_T4'] for stat in ['mapped','unmapped']})
    return out

def get_deep():
    config= yaml.safe_load(record_input(EM/'samples.yaml').read_text())['samples']
    qctab=pd.read_csv(record_input(EM/'qc/general_stats_table.tsv'),sep='\t',encoding='utf-8-sig',na_values=['.']).set_index('Sample')
    genes=pd.read_csv(record_input(EM/'data/gene_bodies.protein_coding.bed'),sep='\t',header=None,names=['chr','start','end','gene_name','gene_id','strand','gene_type','gene_length'])[GENE_COLS]
    assert genes.gene_id.is_unique and genes.gene_id.str.split('.').str[0].is_unique
    assert (genes.gene_length==genes.end-genes.start).all()
    cre=pd.read_csv(record_input(REPOS/'mariner_hi-c/tads/cre_artifact_blacklist.bed'),header=None,sep='\t',names=['chr','start','end','label'])
    genes['cre']=False
    for row in cre.itertuples():
        genes.loc[(genes.chr==row.chr)&(genes.start<row.end)&(genes.end>row.start),'cre']=True
    genes['autosome']=genes.chr.isin(AUT)
    genes['ensembl']=genes.gene_id.str.split('.').str[0]
    genes['duplicate_name']=genes.gene_name.duplicated(keep=False)
    mats={k:[] for k in ('CH','CA')}
    metadata=[]
    for sid in SAMPLES:
        f,=list((EM/'qc/idxstats').glob(f'260629_*_adult_{sid}_*.idxstat'))
        q=qctab.loc[f.stem]
        sam=dict(sample_id=sid,library=f.stem,**config[sid],**get_idxstat(f),adapter_pct=q['% Adapter'],insert_size=qctab.at[f.stem+'.good_mapq','Insert Size'],GC_content=q['GC content'],duplication_pct=q['% Duplication'])
        assert sid.startswith(sam['genotype']+'_'+sam['sex'])
        sam['suffix']=int(sid[-1])
        for ctx, subdir in [('CH',''),('CA','ca')]:
            base=EM/'results'/subdir/'02_aggregate/aggregated'
            a=pd.read_csv(record_input(base/f'{sid}_genebody_mch.tsv'),sep='\t')
            assert a[GENE_COLS].equals(genes[GENE_COLS])
            mats[ctx].append(a[COUNTS].to_numpy(np.int64))
            lam=pd.read_csv(record_input(base/f'{sid}_lambda.tsv'),sep='\t').iloc[0]
            assert lam.sample_id==sid and np.isclose(lam.lambda_ch_rate,lam.lambda_meth_reads/lam.lambda_total_cov)
            if ctx=='CH':
                assert sam['lambda_ch_cov']==lam.lambda_total_cov and sam['lambda_ch_meth']==lam.lambda_meth_reads and abs(sam['lambda_ch_rate']-lam.lambda_ch_rate)<1e-12
            else:
                sam.update(lambda_ca_rate=lam.lambda_ch_rate,lambda_ca_cov=lam.lambda_total_cov,lambda_ca_meth=lam.lambda_meth_reads)
        sam['lambda_cy_rate']=(sam['lambda_ch_meth']-sam['lambda_ca_meth'])/(sam['lambda_ch_cov']-sam['lambda_ca_cov'])
        metadata.append(sam)
    meta=pd.DataFrame(metadata).set_index('sample_id')
    mats={k:np.stack(v,axis=1) for k,v in mats.items()}
    mats['CY']=mats['CH']-mats['CA']
    rates={}
    for ctx,arr in mats.items():
        sites,cov,meth=arr.transpose(2,0,1)
        assert (arr>=0).all() and (cov>=meth).all() and (cov>=sites).all()
        rates[ctx]=np.divide(100*meth,cov,where=cov>0,out=np.full(meth.shape,np.nan))
        keep=((sites.min(1)>=100)&(cov.min(1)>=2500))
        genes[f'{ctx}_pass']=keep
        genes[f'{ctx}_min_sites']=sites.min(1)
        genes[f'{ctx}_min_cov']=cov.min(1)
        genes[f'{ctx}_mean_cov']=cov.mean(1)
        if ctx=='CY': continue
        d=pd.read_csv(record_input(EM/'results'/('ca' if ctx=='CA' else '')/'03_differential/mch_differential_results.tsv'),sep='\t')
        assert d.gene_id.is_unique and set(d.gene_id)==set(genes.gene_id[keep])
        d=d.set_index('gene_id').reindex(genes.gene_id)
        assert np.allclose(d.loc[keep,[s+'_mch' for s in SAMPLES]].to_numpy()*100,rates[ctx][keep],atol=1e-10)
        assert np.allclose(d.loc[keep,'mch_diff']*100,rates[ctx][keep,4:].mean(1)-rates[ctx][keep,:4].mean(1),atol=1e-10)
        for k in ('edger_logFC','edger_fdr'):
            genes[f'{ctx}_{k}']=d[k].to_numpy()
    genes['analysis']=genes.autosome&~genes.cre&genes.CH_pass&genes.CA_pass&genes.CY_pass
    rates['excess']=rates['CA']-rates['CY']
    return genes,meta,mats,rates

def contrast(x):
    return x[:,4:].mean(axis=1)-x[:,:4].mean(axis=1)

def transform(genes,meta,rates):
    """Units for rates and differences are percentage points. Keep signed estimates."""
    keep=genes.analysis.to_numpy()
    rows=[]
    for ctx,y in rates.items():
        fp=100*(meta[f'lambda_{ctx.lower()}_rate'].to_numpy() if ctx!='excess' else (meta.lambda_ca_rate-meta.lambda_cy_rate).to_numpy())
        gen=(meta.genotype=='mut').to_numpy(int)
        sex=(meta.sex=='M').to_numpy(int)
        sl=np.linalg.pinv(np.c_[np.ones(8),gen,sex,fp])[1]
        ctl=y[:,:4].mean(axis=1)
        mut=y[:,4:].mean(axis=1)
        z=y-np.median(y[keep],0)
        norm=z/(np.quantile(y[keep],.75,axis=0)-np.quantile(y[keep],.25,axis=0))
        rnk=np.full_like(y,np.nan)
        rnk[keep]=st.rankdata(y[keep],axis=0)/keep.sum()
        for field,val in dict(ctrl=ctl,mut=mut,d_raw=mut-ctl,d_ols_lambda=y@sl,d_subtract_lambda=contrast(y-fp),d_median_centered=contrast(z),d_iqr_scaled=contrast(norm),d_quantile=contrast(rnk)).items():
            genes[f'{ctx}_{field}']=val
        if ctx!='excess':
            # Hypothetical sensitivity, conditional on oxidized methylated-CG response also applying to CH.
            tp=meta.puc19_cpg_rate.to_numpy()*100
            genes[f'{ctx}_d_puc19_scenario']=contrast(100*(y-fp)/(tp-fp))
        for j,sample in enumerate(SAMPLES):
            rows.append(dict(sample_id=sample,context=ctx,n=keep.sum(),raw_mean=y[keep,j].mean(),raw_median=np.median(y[keep,j]),raw_sd=y[keep,j].std(),q25=np.quantile(y[keep,j],.25),q75=np.quantile(y[keep,j],.75),lambda_rate=fp[j],subtract_lambda_mean=y[keep,j].mean()-fp[j],puc19_CpG=100*meta.puc19_cpg_rate.iloc[j]))
    return pd.DataFrame(rows)

def pilot_qc():
    em=REPOS/'mariner_hi-c/biomodal/emseq'
    pilot=[]
    bias=[]
    for f in sorted((em/'stats/idxstats').glob('260516_*.idxstat')):
        sid='_'.join(f.stem.split('_')[-4:-2])
        rec=dict(sample_id=sid,library=f.stem,genotype=sid.split('_')[0],**get_idxstat(f))
        a=pd.read_csv(record_input(em/f'methylDackelExtracts/mbias/{f.stem}.combined_mbias.tsv'),sep='\t')
        a['chromclass']=a['chr'].mask(a['chr'].isin(AUT),'autosomes')
        a=a.loc[a.chromclass.isin(['autosomes','phage_lambda','plasmid_puc19c'])].copy()
        assert set(a.context)=={'CpG','CHG','CHH'}
        for trim_end in [0,5]:
            t=a.loc[(a.Position>trim_end)&(a.Position<=101-trim_end)]
            for (cc,ctx),group in t.groupby(['chromclass','context']):
                meth=group.nMethylated.sum()
                n=meth+group.nUnmethylated.sum()
                rate=meth/n
                bias.append(dict(sample_id=sid,trim_either_end=trim_end,chrom_group=cc,context=ctx,meth=meth,n=n,rate=rate))
                if not trim_end:
                    rec[f'{cc}_{ctx}']=rate
        pilot.append(rec)
    assert len(pilot)==4
    return pd.DataFrame(pilot),pd.DataFrame(bias)

if __name__=='__main__':
    genes,meta,mats,rates=get_deep()
    summary=transform(genes,meta,rates)
    pilot,bias=pilot_qc()
    long=[]
    for j,sid in enumerate(SAMPLES):
        a=genes[['gene_id']].copy()
        a['sample_id']=sid
        for ctx,m in mats.items():
            for k,cname in enumerate(COUNTS):
                a[f'{ctx}_{cname}']=m[:,j,k]
        long.append(a)
    counts=pd.concat(long,ignore_index=True)
    for name,data in [('deep_meta',meta.reset_index()),('deep_gene',genes),('deep_counts',counts),('deep_sample_summary',summary),('pilot_qc',pilot),('pilot_mbias',bias),('deep_inputs',pd.DataFrame(INPUTS))]:
        data.to_csv(OUT/(name+'.tsv'+('.gz' if len(data)>10000 else '')),sep='\t',index=False,na_rep='NA',float_format='%.12g')
        print(name, data.shape)
    print('all, autosomal, non-Cre autosomal, full selection',len(genes), genes.autosome.sum(), (genes.autosome&~genes.cre).sum(),genes.analysis.sum())
    print('selected without overlap of any other gene',end=' ')
    print('check separately')
    print(genes.loc[genes.analysis,genes.columns[genes.columns.str.contains('_d_')]].describe().T.to_string())
    print('deep');print(meta.T.to_string())
    print('pilot');print(pilot.T.to_string())
    print(summary.to_string(index=False))
