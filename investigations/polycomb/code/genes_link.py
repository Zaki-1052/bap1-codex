# investigations/polycomb/code/genes_link.py
"""Use one landmark per gene, and compare two non-overlapping active sites within the same gene."""
from k36split import *
from gene_units import RDIR
from scipy.stats import norm

GENES=['k36me2_d','k36me3_d','me3_d','k27me1_d','ub_d','ac_d','atac_d','mc_d','hmc_d','sum_d','share_d']
RNA_MATCH=[0,1,3]
RNA_TEST=[2,4,5,6]
def datasets(use):
    d=test_frame(use)
    genes0=read_panel('genes','body',use,filter_eligible=False)
    assert genes0.ensembl.is_unique
    z=genes0[genes0.clean&~genes0.ambiguous_symbol].copy().reset_index(drop=True)
    z['gene_bp']=z.end-z.start
    name_map=read(RDIR/'adult_workbook_te_library_matches.tsv')
    assert name_map.mutual_best.all() and name_map.te_sample.is_unique
    lib=name_map.set_index('te_sample').loc[RNA_LIB].workbook_sample.to_list()
    wb=read(RDIR/'adult_genes.tsv')
    wb=wb[~wb.gene_symbol.duplicated(keep=False)].set_index('gene_symbol').reindex(z.name).reset_index()
    # Retrieved workbook names are historical symbols. Retain only directly corresponding coding genes.
    raw=wb[lib].to_numpy(dtype=float).reshape(-1,2,7)
    v=np.log2(1+raw)
    z['loglength']=np.log2(z.gene_bp)
    z['wb_base']=raw[:,0,RNA_MATCH].mean(axis=1)
    z['wb_start']=v[:,0,RNA_MATCH].mean(axis=1)
    z['wb_test_c']=v[:,0,RNA_TEST].mean(axis=1)
    z['wb_test_m']=v[:,1,RNA_TEST].mean(axis=1)
    z['wb_test_d']=z.wb_test_m-z.wb_test_c
    z['wb_d']=wb.log2FoldChange
    z['wb_fdr']=wb.padj
    for j in range(7):
        z['wb_ctrl'+str(j+1)]=v[:,0,j]
        z['wb_mut'+str(j+1)]=v[:,1,j]
    te=read(RDIR/'adult_te_age_sex_adjusted_genes.tsv')
    te=te[te.biotype.eq('protein_coding')&te.chrom.isin(AUTO)]
    te=te[~te.gene_id_unversioned.duplicated(keep=False)].set_index('gene_id_unversioned').reindex(z.ensembl).reset_index()
    z['te_d']=te.log2FoldChange
    z['te_fdr']=te.padj
    # Include only landmarks inside exactly one GENCODE protein-coding gene.
    p=point(d)
    single=counts(p,genes0)==1
    i,j=find_overlaps(p,z).T
    keep=single[i]
    i,j=i[keep],j[keep]
    assert len(i)==len(np.unique(i))
    a=d.iloc[i].reset_index(drop=True)
    g=z.iloc[j].reset_index(drop=True)
    gcols=['ensembl','name','strand','tss','gene_bp','loglength','overlapping_gene','te_d','te_fdr']+[k for k in g if k.startswith('wb_')]
    x=pd.concat([a,g[gcols],g[GENES].add_prefix('gene_')],axis=1)
    assert x.columns.is_unique
    x['strict_inside']=(x.center>=g.start+2000)&(x.center+2001<=g.end)&(counts(center_window(x,4001),genes0)==1)
    x['pos']=abs(x.center-x.tss)/x.gene_bp
    assert x.pos.between(0,1).all() and x.chrom.equals(g.chrom)
    x['number']=x.groupby('ensembl').row.transform('size')
    x['same_peak']=(x.start>=g.start)&(x.end<=g.end)
    return d,x

def one_gene(q,definition):
    eligible=q[['wb_test_d','te_d','wb_start','RNA' if 'RNA' in q else 'rna_cov_change']].notna().all(axis=1)
    d=q[eligible].copy()
    if definition in ['active','inside','one','isolated','early']: d=d[d.wb_base>=100]
    if definition=='inside':d=d[d.strict_inside]
    if definition=='one':d=d[d.number==1]
    if definition=='isolated':d=d[~d.overlapping_gene]
    if definition=='early':s=['e_ac_c','center'];asc=[False,True]
    else:s=['ac_c','center'];asc=[False,True]
    return d.sort_values(s,ascending=asc).drop_duplicates('ensembl').reset_index(drop=True)

def summarize(d,definition):
    rows=[];sig=[];detail=[];traces=[]
    cols=['wb_start','wb_test_c','wb_test_m','wb_test_d','wb_d','te_d','rna_cov_change','rna_near_100_change',
          'me3_c','me3_d','ac_d','ub_d','k36me2_d','k36me3_d','z_d','atac_d','pc_d','sum_d','hmc_d','f_sum_d','f_hmc_d',
          'pos','loglength','Fold','lnref','e_me3_d','e_ub_d','e_ac_d']+['gene_'+k for k in GENES]
    if len(d)<100:return rows,sig,detail,traces
    samples,me3=source_matrix(d)
    rna=d[[f'wb_{gt}{i+1}' for gt in ['ctrl','mut'] for i in RNA_TEST]].to_numpy(float).reshape(len(d),2,4)
    assert d.ensembl.is_unique
    for score in ['k36me2_d','k36me3_d','me3_d']:
        values=d[score]
        upper=values>=values.quantile(.75);lower=values<=values.quantile(.25)
        keep=upper|lower
        y=upper[keep].to_numpy()
        q=d[keep].reset_index(drop=True)
        for mode in ['raw','basic','activity','gene','region']:
            info=dict(definition=definition,score=score,mode=mode)
            if mode=='raw':x=pd.DataFrame(index=q.index)
            elif mode=='basic':
                # Explicit smaller adjustment for sparse subsets. Report separately even if a larger fit fails.
                x=q[['Fold','ub_c','ub_d','ac_c','ac_d','wb_start','loglength','pos','gc','lntss','e_me3_c']].astype(float)
            else:
                base=U+AC+['gc','lnref','lntss','cgi','atac_c','e_me3_c','pc_c']
                if mode in ['gene','region']:base+=['wb_start','loglength','pos','k27me1_c','z_c']
                if mode=='region':base+=['atac_d','pc_d','f_ub_d','f_ac_d','e_me3_d']
                x=q[base].astype(float).copy()
                for k in ['Fold','ub_d','ac_c','ac_d','pos','wb_start','loglength','gc']:
                    if k in x:x[k+'_sq']=x[k]**2
                x=pd.concat([x,pd.get_dummies(q.chrom,dtype=float,drop_first=True)],axis=1)
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter('error',PerfectSeparationWarning)
                    h,l,bal=weigh(y,x)
            except (PerfectSeparationWarning,BalanceFailure) as exc:
                print('unsupported',info,exc,flush=True)
                detail.append(dict(**info,n=len(d),success=False,reason=str(exc)))
                continue
            detail.append(dict(**info,n=len(d),n_high=int(y.sum()),n_low=int((~y).sum()),ess_high=1/(h@h),ess_low=1/(l@l),
                               max_high=h.max(),max_low=l.max(),success=True,reason=''))
            traces.append(pd.DataFrame(dict(**info,landmark=q.landmark,ensembl=q.ensembl,w_high=h,w_low=l)))
            z=q[cols].to_numpy(dtype=float);ok=np.isfinite(z)
            v=np.nan_to_num(z)
            a=h@v/(h@ok);b=l@v/(l@ok)
            # Resample chromosomes as intact blocks. Hold matching weights fixed.
            chrom,ix=np.unique(q.chrom,return_inverse=True)
            k=len(chrom)
            boot=np.random.default_rng(1309845).multinomial(k,np.ones(k)/k,size=2000)
            by=[]
            for w in (h,l):
                num=np.zeros((k,len(cols)));denom=np.zeros_like(num)
                np.add.at(num,ix,v*w[:,None]);np.add.at(denom,ix,ok*w[:,None])
                den=boot@denom
                by.append(np.divide(boot@num,den,out=np.full_like(den,np.nan),where=den>0))
            lo,hi=np.nanquantile(by[0]-by[1],[.025,.975],axis=0)
            rows.extend([dict(**info,feature=f,high=upper,low=lower,difference=upper-lower,chr_low=bl,chr_high=bh) for f,upper,lower,bl,bh in zip(cols,a,b,lo,hi)])
            contrast=np.einsum('i,ijk->jk',h-l,rna[keep])
            sig.append(dict(**info,feature='wb_test_d',**paired(contrast[1]-contrast[0])))
            if score!='me3_d':
                ht,lt=direct(samples,me3['local'][keep],h,l)
                sig.append(dict(**info,feature='me3_ratio',**pair_stats(ht,lt)))
    return rows,sig,detail,traces

def within_gene(q):
    # Alternate selecting replicates to assess whether differential K36 is repeatable within a gene.
    q=q[q.strict_inside].copy().sort_values(['ensembl','center']).reset_index(drop=True)
    gene=q.groupby('ensembl',sort=False).indices
    pairs=[]
    for label,i in gene.items():
        if len(i)<2:continue
        j,k=np.triu_indices(len(i),k=1)
        for a,b in zip(i[j],i[k]):
            dist=q.at[b,'center']-q.at[a,'center']
            if dist>=4001:pairs.append((label,a,b,dist))
    p=pd.DataFrame(pairs,columns=['gene','a','b','dist'])
    print('nonoverlapping pairs',len(p),'genes',p.gene.nunique(),flush=True)
    out=[];selection=[]
    for mark in ['k36me2','k36me3']:
        values=k36matrix(q,mark)
        for turn,(selector,rest) in enumerate([([0,1],list(range(2,values.shape[2]))),(list(range(2,values.shape[2])),[0,1])]):
            d=values[:,1]-values[:,0]
            q['select']=d[:,selector].mean(axis=1)
            q['held']=d[:,rest].mean(axis=1)
            p['contrast']=q['select'].to_numpy()[p.a]-q['select'].to_numpy()[p.b]
            x=p.loc[p.contrast.abs().groupby(p.gene).idxmax()].copy().reset_index(drop=True)
            # Each gene contributes one pair, oriented by selection libraries only.
            upper=np.where(x.contrast>0,x.a,x.b)
            lower=np.where(x.contrast>0,x.b,x.a)
            assert (q.ensembl.to_numpy()[upper]==q.ensembl.to_numpy()[lower]).all()
            cols=['select','held','me3_d','me3_c','f_me3_d','ub_d','Fold','ac_d','ac_c','ub_c','atac_d','atac_c','pos','k36me2_d',
                  'k36me3_d','rna_cov_change','z_d','ring_d','pc_d','sum_d','mc_d','hmc_d','e_me3_d','z_c','k27me1_d']
            contrast=q.iloc[upper][cols].to_numpy()-q.iloc[lower][cols].to_numpy()
            v=pd.DataFrame(contrast,columns=cols)
            v['chrom']=q.chrom.to_numpy()[upper];v['gene']=x.gene;v['distance']=x.dist
            v['high_id']=q.landmark.to_numpy()[upper];v['low_id']=q.landmark.to_numpy()[lower]
            v['mark']=mark;v['turn']=turn
            selection.append(v)
            for label,xx in [('all',v),('similar',v[(v.ub_d.abs()<=.3)&(v.ac_d.abs()<=.6)])]:
                if len(xx)<10:continue
                chrom,ix=np.unique(xx.chrom,return_inverse=True); k=len(chrom)
                weights=np.random.default_rng(95713).multinomial(k,np.ones(k)/k,size=2500)
                y=xx[cols].to_numpy()
                assert np.isfinite(y).all()
                num=np.zeros((k,len(cols)));np.add.at(num,ix,y)
                boot=(weights@num)/(weights@np.bincount(ix))[:,None]
                s=np.quantile(boot,[.025,.975],axis=0)
                for f,m,lo,hi in zip(cols,y.mean(axis=0),*s):
                    out.append(dict(mark=mark,turn=turn,subset=label,n=len(xx),feature=f,mean=m,lo=lo,hi=hi,positive=int((xx[f]>0).sum())))
    return pd.DataFrame(out),pd.concat(selection,ignore_index=True)

def main(use):
    d,q=datasets(use)
    print('active',len(d),'genic',len(q),'gene number',q.ensembl.nunique(),'strict',q.strict_inside.sum())
    allout=[[],[],[],[]]
    for k in ['all','active','inside','one','isolated','early']:
        a=one_gene(q,k)
        print(k,len(a))
        for store,get in zip(allout,summarize(a,k)):store.extend(get)
    for nm,z in zip(['effects','libraries','support','weights'],allout):
        v=pd.concat(z,ignore_index=True) if nm=='weights' else pd.DataFrame(z)
        write(v,TAB/f'genelink_{use}_{nm}.tsv.gz')
        if nm=='effects':
            print(v[(v['mode']=='gene') & v.feature.isin(['me3_d','gene_me3_d','k36me2_d','k36me3_d','wb_test_d','te_d','rna_cov_change','gene_sum_d'])].pivot(index=['definition','score'],columns='feature',values='difference').round(3).to_string())
    summary,details=within_gene(q)
    write(summary,TAB/f'within_gene_{use}.tsv')
    write(details,TAB/f'within_gene_{use}_pairs.tsv.gz')
    write(q[[*COLUMNS,'center','landmark','name','ensembl','strict_inside','same_peak','number','wb_base','wb_start','wb_test_d','te_d',
             'gene_bp','pos','Fold','me3_d','k36me2_d','k36me3_d','ac_d','ub_d','pc_d']],TAB/f'genelink_{use}_sites.tsv.gz')
    print(summary[summary.feature.isin(['held','me3_d','ub_d','ac_d','k36me2_d','k36me3_d'])].pivot(index=['mark','turn','subset'],columns='feature',values='mean').round(3).to_string())
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('use',choices=['training','holdout','all'])
    main(p.parse_args().use)
