# reviews/audit_contacts/abc.py
"""Trace the current archived ABC gene and element summaries through eligibility restoration."""
from pathlib import Path
import os,sys,hashlib
import numpy as np
import pandas as pd
import bioframe as bf
from scipy.stats import spearmanr

root=Path(os.environ['RESEARCH'])
contact=root/'investigations/contacts'
lab=Path(os.environ['REPOS'])/'mariner_hi-c/abc'
sys.path.insert(0,str(contact/'code'))
from restore_pairs import recover,KEY
coord=['chr','start','end']
products=lab/'results'
def source(p):
    with p.open('rb') as h:print(hashlib.file_digest(h,'sha256').hexdigest(),p)
    return p

def step7(pair):
    # Reproduce the original rule selecting the link by |ΔABC|, then select the strongest product separately.
    k='TargetGene'
    idx=pair.delta_ABC.abs().groupby(pair[k]).idxmax()
    a=pair.loc[idx].set_index(k).copy()
    best=pair.delta_unnorm.abs().groupby(pair[k]).idxmax()
    b=pair.loc[best].set_index(k)
    a['product_max']=b.delta_unnorm
    a['differs']=a.product_max.abs()>a.delta_unnorm.abs()+1e-9
    a['sum_product']=pair.groupby(k).delta_unnorm.sum()
    a['sum_abc']=pair.groupby(k).delta_ABC.sum()
    a['joint']=(a.delta_ABC.abs()>.01)&(a.log2FC.abs()>.5)&(a.padj<.05)
    return a

def step10(pair):
    u=pair.groupby(coord,sort=False)
    s=u.agg(wt=('activity_base_WT','first'),ko=('activity_base_KO','first'),
            mean_delta_abc=('delta_ABC','mean'),mean_delta_unnorm=('delta_unnorm','mean'),
            n_genes=('TargetGene','size'),category=('class','first'))
    s['delta_activity']=s.ko-s.wt
    s['variable']=(u.activity_base_KO.nunique()>1)|(u.activity_base_WT.nunique()>1)
    print('candidate elements',len(s),'within-element activity discordance',s.variable.sum())
    return s

def match(regions,db,shift):
    x=regions.reset_index()[coord].rename(columns={'chr':'chrom'})
    # Historical GRanges start equals BED start. Use start+1 in GRanges for the BED-consistent version.
    x.start-=shift
    y=db.rename(columns={'Peak_Chr':'chrom','Peak_Start':'start','Peak_End':'end'}).copy()
    y.start-=1
    ov=bf.overlap(x,y[['chrom','start','end','Fold']],how='inner',return_overlap=True,return_index=True)
    ov['size']=ov.overlap_end-ov.overlap_start
    best=ov.sort_values(['index','size','index_'],ascending=[True,False,True]).drop_duplicates('index')
    z=regions.iloc[best['index']].copy()
    z['Fold']=best.Fold_.to_numpy()
    z['peak']=best.index_.to_numpy()
    return z
def main(out):
    out.mkdir(exist_ok=False)
    print(sys.version,np.__version__,pd.__version__,bf.__version__)
    for file in ['step6_delta_abc.py','step7_rnaseq_integration.py','step10_k119ub_abc_correlation.R']:
        source(lab/'scripts'/file)
    source(contact/'code/restore_pairs.py')
    before=pd.read_table(source(products/'delta_abc_all_pairs.tsv'))
    changed=pd.read_table(source(contact/'results/abc_restored_pairs.tsv.gz'))
    fixed=recover(before,changed)
    print('restored links',fixed.restored_genotype.ne('neither').sum())
    wtko=[]
    for g in ['WT','KO']:
        f=lab/'repo/results'/f'{g}_cerebellum/Neighborhoods/EnhancerList.txt'
        e=pd.read_table(source(f),usecols=coord+['activity_base']).set_index(coord)
        assert e.index.is_unique
        check=e.reindex(pd.MultiIndex.from_frame(fixed[coord])).activity_base.to_numpy()
        np.testing.assert_allclose(fixed['activity_base_'+g],check,atol=1.e-6,rtol=0)
    both=pd.read_table(source(products/'delta_abc_with_rnaseq.tsv'))
    prior=pd.read_table(source(products/'gene_level_summary.tsv')).set_index('TargetGene')
    first=step7(both)
    fixed7=step7(both[KEY+['log2FC','padj']].merge(fixed,on=KEY,validate='1:1'))
    assert set(first.index)==set(prior.index)
    for key,oldcol in [('delta_ABC','max_delta_abc'),('delta_unnorm','max_delta_unnorm'),('start','top_enh_start'),('joint','dysregulated')]:
        np.testing.assert_allclose(first[key],prior.loc[first.index,oldcol],atol=1.e-7,rtol=0)
    print('changed top coordinate',((first[coord]!=fixed7[coord]).any(axis=1)).sum(),'joint screen disagreement',first.joint.ne(fixed7.joint).sum())
    rows=[]
    for variant,z in [('staged',first),('restored',fixed7)]:
        for label,u in [('all',z),('DE',z.loc[z.padj<.05]),('joint',z.loc[z.joint])]:
            print(variant,label,'strictly larger product available',u.differs.sum(),len(u))
            for key in ['delta_ABC','delta_unnorm','product_max','sum_abc','sum_product']:
                rows.append(dict(input=variant,panel=label,predictor=key,n=len(u),rho=spearmanr(u[key],u.log2FC).statistic,
                                 agree=int((u[key]*u.log2FC>0).sum()),ties=int((u[key]*u.log2FC==0).sum())))
    pd.DataFrame(rows).to_csv(out/'rna.tsv',sep='\t',index=False)
    u=step10(before)
    v=step10(fixed)
    assert v.variable.sum()==0
    db=pd.read_table(source(lab/'K119ub_allATAC_diffbind_results_summit_appended_ap.txt'))
    assert (db.Peak_End-db.Peak_Start+1==db.width).all()
    saved=pd.read_table(source(products/'k119ub_abc_enhancer_merged.tsv')).set_index(coord)
    a=match(u,db,1)
    b=match(v,db,1)
    c=match(v,db,0)
    assert len(saved)==len(a) and set(saved.index)==set(a.index)
    for key in ['delta_activity','mean_delta_abc','mean_delta_unnorm','Fold','n_genes']:
        np.testing.assert_allclose(a[key],saved.loc[a.index,key],atol=1.e-10,rtol=0)
    print('matched','variable',sum(a.variable),'first activity changed',sum(~np.isclose(a.delta_activity,b.delta_activity)),
           'activity sign reversed',sum(a.delta_activity*b.delta_activity<0))
    print('BED change, coordinate symmetric difference',len(set(b.index)^set(c.index)),
          'different selected peak on shared elements',sum(b.peak.loc[b.index.intersection(c.index)]!=c.peak.loc[b.index.intersection(c.index)]))
    rows=[]
    for variant,z in [('staged',a),('restored',b),('restored_bed',c)]:
        for label,d in [('all',z),('nonpromoter',z[z.category.ne('promoter')])]:
            for key in ['delta_activity','mean_delta_abc','mean_delta_unnorm']:
                rows.append(dict(input=variant,subset=label,predictor=key,n=len(d),peaks=d.peak.nunique(),
                                 rho=spearmanr(d[key],d.Fold).statistic))
    print(pd.DataFrame(rows).round(4).to_string(index=False))
    pd.DataFrame(rows).to_csv(out/'activity.tsv',sep='\t',index=False)
    c.reset_index().to_csv(out/'elements.tsv.gz',sep='\t',index=False,compression={'method':'gzip','mtime':0})
    fixed7[['chr','start','end','delta_ABC','delta_unnorm','product_max','sum_abc','sum_product','joint','log2FC','padj']].to_csv(
        out/'genes.tsv.gz',sep='\t',compression={'method':'gzip','mtime':0})
if __name__=='__main__':main(Path(sys.argv[1]))
