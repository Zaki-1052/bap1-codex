# investigations/architecture/code/comparator_dna.py
"""Independent P22 accessibility changes as region-level predictors."""
from perturbations import *
from profiles import centered
from omics import by_group

def run():
    d,a,e,M,b=features()
    x=pd.read_csv(W/'GSE138822_chd4DhsDiffBindDeSeq2ReportAll.txt.gz',sep=' ').rename(columns={'seqnames':'chrom'})
    assert ((x.end-x.start+1)==x.width).all()
    err=(x.Conc_wt-x.Conc_ko-x.Fold).abs().max()
    assert err<.016
    print('all peaks, max rounding discrepancy',len(x),err)
    x=x[x.chrom.isin(AUTOS)].copy()
    x['mid']=((x.start-1+x.end)//2).astype(int)
    x['idx']=centered(x,x.mid)
    sub=pd.read_parquet(WORK/'retained/contacts/pc1_bins.parquet',columns=['chrom','start','end','clean'],use_threads=False)
    x=x.assign(start=(x.mid//25000)*25000).merge(sub[sub.clean][['chrom','start']],on=['chrom','start'],validate='m:1')
    x=x[x.idx.isin(d.index)].assign(delta=-x.loc[x.idx.isin(d.index),'Fold'])
    q=x.groupby('idx').agg(n=('delta','size'),mean=('delta','mean'),median=('delta','median'),base=('Conc','mean')).reindex(d.index)
    print(len(x),q.n.describe())
    write(q.reset_index(),'chd4_dnase_regions.tsv')
    valid=np.zeros(N,bool);valid[d.index]=True
    ranges=[];colors=[]
    for lib in CHD:
        y=matrix_scores(full(packed(lib)),valid)
        ranges.append(np.log2(y['w_ultra']/y['w_near']))
        colors.append(y['all'])
    profiles={k:by_group(M[k]) for k in ['mc','hmc','total','fraction','RNA_sum','RNA_gene','ub','ac','me3','atac']}
    profiles.update({k:np.split(b[k],4,axis=1) for k in ['pc','raw_all','u10_near','u10_trans','transAB']})
    profiles.update({'Chd4_range':np.split(np.stack(ranges).T,2,axis=1),'Chd4_color':np.split(np.stack(colors).T,2,axis=1)})
    rows=[]
    for min_n,met in [(10,'mean'),(10,'median'),(30,'mean')]:
        for mark,groups in profiles.items():
            y=np.column_stack(groups)
            ok=(q.n>=min_n).to_numpy()&np.isfinite(y).all(axis=1)
            group_idx=np.cumsum([v.shape[1] for v in groups])[:-1]
            raw=z(q.loc[ok,met].to_numpy())
            peak=np.column_stack([np.log(q.n[ok]),q.base[ok]])
            spec=np.column_stack([peak,covariates(d)['base'][ok],a.loc[ok,['neonatal','early','late','aged']]])
            for cov,ctl in [('none',None),('adjust',spec)]:
                X=residual(raw,ctl)
                Y=residual(y[ok],ctl)
                scores=np.split(slope(X,Y),group_idx)
                mu=np.column_stack([k.mean(axis=1) for k in np.split(Y,group_idx,axis=1)])
                tests=CON if len(groups)==4 else {'genotype':np.array([-1,1])}
                ch=chromstats(d.chrom.to_numpy()[ok],X,mu@np.stack(list(tests.values())).T)
                for j,(k,c) in enumerate(tests.items()):
                    rows.append(dict(method=met,min_n=min_n,assay=mark,contrast=k,cov=cov,bins=ok.sum(),
                                     r=np.mean(z(X)*z(mu@c)),**welch(scores,c),**ch.iloc[j].to_dict()))
    res=pd.DataFrame(rows)
    write(res,'chd4_dnase_effects.tsv')
    print(res.query("min_n==10 & method=='mean' & cov=='adjust' & contrast in ['adult','genotype']").round(4).to_string(index=False))
if __name__=='__main__':run()
