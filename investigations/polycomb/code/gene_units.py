# investigations/polycomb/code/gene_units.py
"""Distinguish assigned peak summaries, matched-window contrasts and cell-type transcription at fixed genes."""
from anchors import *
from measure import get_signal,binned_average,gc_and_calls
from scipy.stats import spearmanr,t
from itertools import combinations
import argparse

RDIR=R/'investigations/rna/tables'
MARK6=['k36me2','k36me3','me3','ac','ub','atac']
def tracks_of(m,gt,add=False):
    if m=='k36me2' and add:
        return [f'adult_k36me2_{gt}_main_{i}' for i in range(1,7)]
    return tracknames(m,gt)

def add_stats(s):
    out={}
    for m in MARK6:
        for mode in (('full','primary') if m=='k36me2' else ('primary',)):
            ctrl=s[tracks_of(m,'ctrl',mode=='full')].to_numpy(dtype='f8')
            mut=s[tracks_of(m,'mut',mode=='full')].to_numpy(dtype='f8')
            pre=m+('_all' if mode=='full' else '')
            out[pre+'_d']=np.log2(1+mut).mean(axis=1)-np.log2(1+ctrl).mean(axis=1)
            out[pre+'_ratio']=np.log2((mut.mean(axis=1)+.1)/(ctrl.mean(axis=1)+.1))
            out[pre+'_rank']=st.rankdata(mut,axis=0).mean(axis=1)/len(s)-st.rankdata(ctrl,axis=0).mean(axis=1)/len(s)
    return pd.DataFrame(out)

def old_coordinates():
    a=read(TAB/'old_profile.tsv.gz')
    x=a[a.me2_Fold.notna()|a.me3_Fold.notna()].copy()
    data=[]
    for key in ['me2','me3']:
        z=x.dropna(subset=[key+'_Fold']).copy().reset_index(drop=True)
        sites=pd.DataFrame(dict(chrom=z[key+'_seqnames'],start=z[key+'_start'].astype(int)-1,end=z[key+'_end'].astype(int),
                                old_gene=z.gene,anchor=key,reported=z[key+'_fold'],fdr=z[key+'_fdr']))
        sites=clean(sites[sites.chrom.isin(AUTO)])
        data.append(sites)
    q=pd.concat(data,ignore_index=True)
    hcols=list(dict.fromkeys([f for m in MARK6 for gt in ['ctrl','mut'] for f in tracks_of(m,gt,True)]))
    sig=np.empty((len(q),len(hcols)))
    ncg=np.empty(len(q),int);cg=np.empty((len(q),16,2))
    for chrom,ix in q.groupby('chrom').indices.items():
        u=q.iloc[ix]
        start,end=u.start.to_numpy(),u.end.to_numpy()
        for j,tr in enumerate(hcols):
            sig[ix,j]=binned_average(get_signal(chrom,tr),start,end)
        _,ncg[ix],cg[ix]=gc_and_calls(chrom,start,end)
        print('measured',chrom,len(ix),flush=True)
    assert np.isfinite(sig).all()
    h=pd.DataFrame(sig,columns=hcols)
    y=pd.DataFrame(cg.reshape(len(cg),-1),columns=ecolumns())
    tab=pd.concat([q,add_stats(h),cgsummary(y)],axis=1)
    tab['ncg']=ncg
    assert tab.columns.is_unique
    tab.to_parquet(RET/'assigned.parquet',compression='zstd',index=False)

def genes(use):
    d=read_panel('genes','body',use,filter_eligible=False)
    d=d[d.clean&~d.ambiguous_symbol].copy()
    d['bp']=d.end-d.start
    a=read(TAB/'old_profile.tsv.gz').rename(columns={'start':'old_start','end':'old_end','gene':'name'})
    d=d.merge(a,on='name',how='left',validate='one_to_one')
    d['same']=d.chr.eq(d.chrom)&d.old_start.eq(d.start)&d.old_end.eq(d.end-1)
    # The stage-specific common counts can omit a small number of sites.
    print('Gene crosswalk',len(d),'matches by name',d.chr.notna().sum(),'same coordinates',d.same.sum())
    h=fetch('genes','body').set_index('row').loc[d.row].reset_index(drop=True)
    yu=add_stats(h)
    for c in yu:
        if c in d:
            np.testing.assert_allclose(d[c],yu[c],atol=1e-6)
        else:d[c]=yu[c]
    q=read(RDIR/'adult_te_age_sex_adjusted_genes.tsv')
    q=q[q.biotype.eq('protein_coding')&q.chrom.isin(AUTO)].copy()
    q=q[~q.gene_id_unversioned.duplicated(keep=False)]
    q=q.rename(columns=dict(gene_id_unversioned='ensembl',log2FoldChange='RNA',baseMean='expression',padj='rna_fdr'))
    d=d.merge(q[['ensembl','RNA','expression','rna_fdr']],on='ensembl',how='left',validate='one_to_one')
    w=read(RDIR/'adult_genes.tsv')
    w=w[~w.gene_symbol.duplicated(keep=False)].rename(columns=dict(gene_symbol='name',log2FoldChange='workbook_RNA',baseMean='workbook_mean',padj='workbook_fdr'))
    d=d.merge(w[['name','workbook_RNA','workbook_mean','workbook_fdr']],on='name',how='left',validate='one_to_one')
    return d

def stat(a,b,chrom,jk=True):
    if len(a)<3 or np.std(a)==0 or np.std(b)==0:
        return dict(n=len(a),rho=np.nan,low=np.nan,high=np.nan,nchrom=len(np.unique(chrom)))
    rho=float(spearmanr(a,b).statistic)
    labels=np.unique(chrom)
    low=high=np.nan
    if jk and len(labels)>3 and abs(rho)<1-1e-7:
        rs=np.array([spearmanr(a[chrom!=c],b[chrom!=c]).statistic for c in labels])
        if np.isfinite(rs).all() and (abs(rs)<1).all():
            z=np.arctanh(rs)
            s=np.sqrt((len(z)-1)*np.mean((z-z.mean())**2))
            low,high=np.tanh(np.arctanh(rho)+np.array([-1,1])*s*t.ppf(.975,len(z)-1))
    return dict(n=len(a),rho=rho,low=low,high=high,nchrom=len(labels))

def ranks(d,subset,pairs,jk=True):
    out=[]
    for k,l in pairs:
        z=d[[k,l,'chrom']].dropna()
        out.append(dict(subset=subset,x=k,y=l,**stat(z[k].to_numpy(),z[l].to_numpy(),z.chrom.to_numpy(),jk)))
    return out

def main(use):
    d=genes(use)
    both=d.me2_fold.notna()&d.me3_fold.notna()&d.same
    selected=d.me2_fold.notna()&d.same
    q=pd.read_parquet(RET/'assigned.parquet',use_threads=False)
    q=q[q.clean & q.chrom.isin(d.chrom.unique())]
    assert q[q.anchor=='me2'].old_gene.is_unique and q[q.anchor=='me3'].old_gene.is_unique
    a=q[q.anchor=='me2'].rename(columns={'old_gene':'name'}).set_index('name')
    b=q[q.anchor=='me3'].rename(columns={'old_gene':'name'}).set_index('name')
    for nm,ref in [('site2',a),('site3',b)]:
        for field in ['k36me2_d','k36me2_all_d','k36me3_d','me3_d','mc_d','hmc_d','sum_d']:
            d[nm+'_'+field]=ref[field].reindex(d.name).to_numpy()
    full=d.ncg.ge(10)&d.in_evoC
    active=d.expression.ge(100)
    scopes={
      'all_coding':d.clean,'same_genes':d.same,'old_me2':selected,'old_both':both,
      'complete_regions':full,'low_rna':full & d.expression.lt(10),'intermediate_rna':full&d.expression.between(10,99.999999),
      'active':full & active,'isolated_active':full & active & ~d.overlapping_gene,
      'long_active':full&active&d.bp.ge(10000),'long_active_isolated':full&active&d.bp.ge(10000)&~d.overlapping_gene,
      'old_both_active':both&active,'old_both_in_body':both&d.me2_inside.eq(True)&d.me3_inside.eq(True)}
    counts=[]
    vars_=['k36me2_d','k36me3_d','ub_d','ac_d','me3_d','atac_d','RNA','mc_d','hmc_d','sum_d','share_d']
    pairs=list(combinations(vars_,2))
    pairs+=[('k36me2_ratio','k36me3_ratio'),('k36me2_rank','k36me3_rank'),('k36me2_all_d','k36me3_d'),
             ('k36me2_d','workbook_RNA'),('k36me3_d','workbook_RNA'),('workbook_RNA','RNA'),
             ('mc_diff','mc_d'),('hmc_diff','hmc_d'),('k36me2_d','mc_diff'),('k36me2_d','hmc_diff')]
    oldpairs=[
       ('me2_fold','me3_fold'),('me2_fold','mc_diff'),('me2_fold','hmc_diff'),('me2_fold','k27me3_fold'),
       ('me2_fold','k36me2_d'),('me3_fold','k36me3_d'),('me2_fold','site2_k36me2_all_d'),('me3_fold','site3_k36me3_d'),
       ('site2_k36me2_d','site3_k36me3_d'),('site2_k36me2_d','site2_k36me3_d'),('site3_k36me2_d','site3_k36me3_d'),
       ('site2_k36me2_d','site2_me3_d'),('site3_k36me2_d','site3_me3_d'),('site2_k36me2_d','site2_mc_d'),
       ('site2_k36me2_d','site2_hmc_d'),('site2_k36me2_d','site2_sum_d'),('me2_fold','RNA'),('me3_fold','RNA')]
    stats=[]
    for name,mask in scopes.items():
        w=d[mask].copy()
        counts.append(dict(subset=name,n=len(w),n_rna=w.RNA.notna().sum(),n_commonCG=w.ncg.gt(0).sum(),
                     median_bp=w.bp.median(),median_expression=w.expression.median(),median_cg=w.ncg.median()))
        stats+=ranks(w,name,pairs+(oldpairs if name.startswith('old') else []),jk=not name.startswith(('low','inter','old_both_')))
        print(name,len(w),flush=True)
    summary=pd.DataFrame(stats)
    write(summary,TAB/f'gene_units_{use}.tsv')
    write(pd.DataFrame(counts),TAB/f'gene_units_{use}_n.tsv')
    kept=list(dict.fromkeys(['chrom','start','end','name','ensembl','same','expression','bp','ncg','overlapping_gene','in_evoC','rna_fdr',
              *[item for pair in pairs+oldpairs for item in pair]]))
    write(d[kept],TAB/f'gene_units_{use}_trace.tsv.gz',float_format='%.8g')
    print(summary[summary.x.eq('k36me2_d')].pivot(index='subset',columns='y',values='rho').round(3).to_string())
    print(summary[(summary.subset=='old_both')&summary.x.str.startswith(('site','me2_','me3_fold'))].round(3).to_string(index=False))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('scope',choices=['prepare','training','all','holdout'])
    args=p.parse_args()
    if args.scope=='prepare':old_coordinates()
    else:main(args.scope)
