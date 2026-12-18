# investigations/architecture/code/external.py
"""Ask independent sorted-cell measurements about the same matched regions."""
from omics import *
import pyBigWig

def summarize(data,name):
    pairs=read('matched.tsv.gz').query("form=='mid'")
    out=[]
    for k in data:
        if k in ('n','sites'):continue
        high=data[k].reindex(pairs.gain_idx).to_numpy()
        low=data[k].reindex(pairs.loss_idx).to_numpy()
        valid=np.isfinite(low+high)
        delta=high[valid]-low[valid]
        ch=pd.get_dummies(pairs.chrom[valid]).to_numpy(float)
        w=np.random.default_rng(716).multinomial(ch.shape[1],np.repeat(1/ch.shape[1],ch.shape[1]),4000)
        a,b=np.quantile((w@(ch.T@delta))/(w@ch.sum(0)),[.025,.975])
        out.append([k,len(delta),high[valid].mean(),low[valid].mean(),delta.mean(),a,b,(delta>0).sum(),(delta<0).sum()])
    df=pd.DataFrame(out,columns=['metric','pairs','gain','loss','difference','chr_lo','chr_hi','positive','negative'])
    print(df.round(4).to_string(index=False))
    write(df,name+'_contrasts.tsv')
    write(data.reset_index(),name+'_regions.tsv')
def granular():
    d,b=load()
    g=pd.read_csv(W/'GSE95599_Methylation_Hydroxymethylation_GC_MellenM_genes.txt.gz',sep='\t').dropna(how='all')
    r=pd.read_csv(W/'GSE95583_Nuclear_RNA_GC_MellenM_genes.bed.txt.gz',sep='\t').dropna(how='all')
    key=['Gene name','Refseq ID','Chr','Start','End','Strand']
    x=g.merge(r,on=key,validate='1:1')
    print('joint RefSeq',len(x),'source',len(g),len(r))
    assert len(x)==len(g)==len(r)
    x=x[key+[' 5mCG/CG',' 5hmCG/CG','nuclear RNA-Seq RPKM']].copy()
    x.columns=['gene','transcript','chrom','start','end','strand','mc','hmc','rna']
    x=x[x.chrom.isin(AUTOS)]
    assert x.mc.between(0,1).all() and x.hmc.between(0,1).all() and x.rna.ge(0).all()
    print('autosomal',len(x),'both zero',(x.hmc+x.mc).eq(0).sum())
    # Restrict to one unambiguously located autosomal gene per symbol and
    # retain its longest mRNA transcript, breaking ties by accession.
    x=x[x.transcript.str.startswith('NM_')&(x.mc+x.hmc>0)].copy()
    x=x[x.groupby('gene').chrom.transform('nunique')==1]
    x['size']=x.end-x.start
    x=x.sort_values(['size','transcript'],ascending=[False,True]).drop_duplicates('gene').copy()
    x['idx']=centered(x,(x.start+x.end)//2)
    x=x[x.idx.isin(d.index)]
    assert ((x.end>=x.start)&(x.start>0)).all()
    x['log_rna']=np.log2(1+x.rna)
    x['mc']*=100;x['hmc']*=100
    write(x,'sorted_granule_genes.tsv.gz')
    print('genes',len(x))
    out=x.groupby('idx').agg(n=('hmc','size'),mc=('mc','mean'),hmc=('hmc','mean'),log_rna=('log_rna','mean'))
    summarize(out,'sorted_granule')
def purkinje():
    # Same dyads covered in all lab samples. Require both Purkinje strands
    # in every merged track to avoid age-dependent strand representation.
    pair=read('matched.tsv.gz').query("form=='mid'")
    use=np.r_[pair.gain_idx,pair.loss_idx]
    panel=pd.read_parquet(WORK/'retained/contacts/pc1_bins.parquet',columns=['clean','chrom','start'],use_threads=False)
    panel=panel[panel.clean].copy()
    panel['idx']=centered(panel,panel.start)
    panel=panel[panel.idx.isin(use)]
    meta=read('omics_tracks.tsv').query("mark=='hmc'").sample_id
    cases=WORK/'retained/development/purkinje'
    files={age+'_'+suffix:cases/f'purkinje_{age}_{tag}_CpG_merged.bw' for age in ('p7','adult')
           for tag,suffix in [('hydroxy','hmc'),('methyl','mc')]}
    samples={k:pyBigWig.open(str(fn)) for k,fn in files.items()}
    results=[]
    for c in AUTOS:
        with np.load(WORK/'retained/cg'/f'{c}.npz') as src:
            p=src['pos'];y=src['rates']
            assert np.array_equal(src['sample_id'],meta)
        ok=np.all(y>=0,axis=(1,2))&np.isin(p//25000,panel[panel.chrom==c].start.to_numpy()//25000)
        y=y[ok].astype('d')/10
        p=p[ok]
        values={}
        for k,bw in samples.items():
            assert bw.chroms()[c]==LENGTH[c]
            v=np.full(len(p),np.nan)
            for center in np.unique((p+500000)//SIZE):
                lo=max(0,int(center-0.5)*SIZE) if center<1 else int(center)*SIZE-500000
                hi=min(int(center)*SIZE+500001,int(LENGTH[c]))
                a,b=p.searchsorted([lo,hi-1])
                raw=np.asarray(bw.intervals(c,lo,hi))
                assert np.all(raw[:,1]-raw[:,0]==1) and np.all(np.diff(raw[:,0])>0)
                assert raw[:,2].min()>=-1e-6 and raw[:,2].max()<=1+1.e-6
                loc=p[a:b,None]+[0,1]
                j=np.searchsorted(raw[:,0],loc).clip(max=len(raw)-1)
                good=np.all(raw[j,0]==loc,axis=1)
                v[a:b][good]=raw[j[good],2].mean(axis=1)*100
            values[k]=v
        for mark,tag in enumerate(['mc','hmc']):
            for label,i in zip(['P12control','P12mut','adultcontrol','adultmut'],[0,4,8,12]):
                values[label+'_'+tag]=y[:,i:i+4,mark].mean(axis=1)
        z0=pd.DataFrame(values).dropna()
        z0['idx']=(p[z0.index]+500000)//SIZE+IX[c,0]
        print(c,len(z0),len(p))
        results.append(z0.groupby('idx').mean().assign(sites=z0.groupby('idx').size()))
    for v in samples.values():v.close()
    d=pd.concat(results)
    print('coverage',d.sites.describe())
    d=d[d.sites>=100].copy()
    for k in ('mc','hmc'):
        for label,a,b in [('purkinje','p7','adult'),('control','P12control','adultcontrol'),('mutant','P12mut','adultmut')]:
            d[label+'_age_'+k]=d[b+'_'+k]-d[a+'_'+k]
    summarize(d,'purkinje')
if __name__=='__main__':
    for stage in sys.argv[1:]:
        {'granule':granular,'purkinje':purkinje}[stage]()
