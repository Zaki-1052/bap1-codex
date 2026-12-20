# investigations/gene_contacts/code/reference.py
"""External normal granule RNA and H3K27ac on the gene contact grid."""
from inputs import read,save,TARGET,ROOT,TRACK,WORK,note,AUTOS
from strength import np,pd
import pyBigWig


def external(z):
    r=read(ROOT/'investigations/perturbation_rna/results/sepp_gene_reference.tsv.gz')
    q=r.set_index('gid')
    assert q.index.is_unique
    a=q.reindex(z.gene_id.str.split('.').str[0]).reset_index(drop=True)
    valid=a.feature_type.eq('protein_coding')
    out=z[['chrom','start','gene','gene_id']].copy()
    out['symbol_match']=valid&a.symbol.eq(z.name)
    for label in ['P7','P14','adult']:
        base=label+'_GC_defined_'
        assert a.loc[valid,base+'n_donors'].eq(2).all()
        for cls in ['gc','other']:
            x=a[base+'mean_'+cls+'_cpm'].where(valid)
            out[label+'_'+cls]=np.log2(.5+x)
    print('stable ids',valid.sum(),'equal names',out.symbol_match.sum(),'in',len(z))
    return out


def profiles(d):
    files=read(ROOT/'investigations/nuclear/results/external_marks.tsv').set_index('file')
    checks=[]
    for day in [4,8,14]:
        name=f'GSE339012_H3K27ac_IVEd{day}_ctrl.bigwig'
        path=note(WORK/'downloads/nuclear'/name)
        assert files.at[name,'sha256']==TRACK[-1][-1]
        values=np.full(len(d),np.nan)
        with pyBigWig.open(str(path)) as h:
            for chrom,g in d.groupby('chrom',sort=False):
                begin=g.start.to_numpy()
                assert np.min(begin)>=0 and (begin+5000<=h.chroms(chrom)).all()
                # Read each 5 Mb block once. All values are exact bases, no BigWig zoom.
                for block,p in g.groupby(g.start//5000000):
                    left=block*5000000
                    right=min(h.chroms(chrom),left+5000000)
                    weights=h.values(chrom,int(left),int(right),numpy=True)
                    assert np.isfinite(weights).all() and np.min(weights)>=0
                    avg=weights[:len(weights)//5000*5000].reshape(-1,5000).mean(axis=1,dtype='f8')
                    values[p.index]=avg[(p.start-left)//5000]
                ids=np.linspace(0,len(g)-1,5).astype(int)
                for idx in g.index[ids]:
                    pos=d.start[idx]
                    check=h.stats(chrom,int(pos),int(pos+5000),type='mean',exact=True)[0]
                    np.testing.assert_allclose(check,values[idx],rtol=2.e-6,atol=2.e-7)
                    checks.append([day,chrom,pos,values[idx],check])
        assert np.isfinite(values).all()
        d[f'ac{6+day}']=np.log2(values+.05)
        print('Zhao d',day,np.quantile(values,[0,.25,.5,.75,1]),flush=True)
    save(pd.DataFrame(checks,columns=['ive_day','chrom','start','per_base','source_stats']),'external_qc.tsv')


if __name__=='__main__':
    z=read(TARGET/'states.parquet')
    d=external(z)
    profiles(d)
    save(d,'external.parquet')
    save(pd.DataFrame(TRACK,columns=['root','file','bytes','sha256']),'sources_external.tsv')
    print('all references',d.notna().all(axis=1).sum())
