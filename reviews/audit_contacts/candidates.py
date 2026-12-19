# reviews/audit_contacts/candidates.py
"""Recover the pre-selection graph and freeze a resolution rule independent of old differential tests."""
from overlap import *
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.stats import spearmanr

coord=['chr1','start1','end1','chr2','start2','end2','resolution']
rep=Path(os.environ['REPOS'])/'mariner_hi-c/loops'
local=lab/'hic/cool/mariner_hi-c/loops'
out=Path(sys.argv[1])
def read(path):return pd.read_table(source(path),na_values=['.'])

def load_old(age,tag):
    path=rep/'outputs'/tag
    bedfile='bedpe_final/merged_all_loops_nonredundant.bedpe'
    original=read(path/bedfile)
    actual=read(local/'outputs'/tag/bedfile)
    pd.testing.assert_frame_equal(original,actual)
    archive=read(path/'merged_loops/merged_all_results.tsv')
    pd.testing.assert_frame_equal(original[coord+['FDR','n_overlaps']],archive[coord+['FDR','n_overlaps']])
    raws=[]
    for k in [5,10,25]:
        b=read(path/f'edgeR_results_res_{k}kb/primary_analysis/all_results_primary.tsv')
        b['resolution']=1000*k
        np.testing.assert_allclose(read(path/f'bedpe_final/{k}kb_all_loops.bedpe').FDR,b.FDR)
        raws.append(b[coord+['FDR','PValue','logFC','loop_id']])
    v=pd.concat(raws,ignore_index=True)
    print(age,'before selection',len(v),'archive candidates',sum(original.n_overlaps),'coordinate duplicates',sum(v.duplicated(coord)))
    assert (v.start1%v.resolution==0).all() and (v.start2%v.resolution==0).all()
    assert (v.end1-v.start1==v.resolution).all() and (v.end2-v.start2==v.resolution).all()
    assert v.chr1.eq(v.chr2).all()
    # Rebuild archived connected components using L-infinity distance on ordered starts.
    edges=[]
    for chrom,sub in v.groupby('chr1'):
        pairs=cKDTree(sub[['start1','start2']]).query_pairs(10000,p=np.inf,output_type='ndarray')
        edges.append(sub.index.to_numpy()[pairs])
    i,j=np.vstack(edges).T
    n,v['cluster']=connected_components(coo_matrix((np.ones(len(i)),(i,j)),shape=(len(v),len(v))),directed=False)
    print(age,n,'clusters vs archived',len(original))
    assert n==len(original)
    grp=v.groupby('cluster')
    v['n']=grp.cluster.transform('size')
    best=grp.FDR.transform('min')
    # Exact historical tie-breaks are verified by matching all output coordinates.
    v['historical']=False
    v.loc[grp.FDR.idxmin(),'historical']=True
    chosen=v[v.historical].sort_values('cluster').reset_index(drop=True)
    assert (chosen.FDR.to_numpy()==grp.FDR.min().to_numpy()).all()
    pd.testing.assert_frame_equal(chosen[coord+['FDR','logFC']],original[coord+['FDR','logFC']],check_dtype=False)
    np.testing.assert_array_equal(chosen.n,original.n_overlaps)
    # Finite, pre-specified ordering. Use finest available resolution, breaking ties by start coordinates.
    v['finest']=~v.sort_values(['resolution','start1','start2']).duplicated('cluster').reindex(v.index)
    assert v.finest.sum()==n
    chosen=v[v.historical].sort_values("cluster").reset_index(drop=True)
    same=int((v.historical&v.finest).sum())
    print('same coordinate under finest',same,'of',n)
    paper=read(loop.parent/f'diffhic_3x3_loops_{age}.tsv')
    z=paper.merge(chosen[coord+['FDR','logFC','n','cluster','finest']],on=coord,validate='1:1',suffixes=['','_former'])
    assert len(z)==len(paper)
    z['multi']=z.n>1
    print(z.groupby(['multi','finest','direction']).size())
    print('historical vs current logFC rho',spearmanr(z.logFC,z.logFC_former).statistic)
    v['age']=age
    return v.rename(columns={'logFC':'old_fc','PValue':'old_p','FDR':'old_q','loop_id':'old_id'})

if __name__=='__main__':
    out.mkdir(exist_ok=True)
    print(sys.version,pd.__version__,np.__version__)
    for f in ['edgeR.R','downstream_analysis.R','extract_counts.R','aggregate.R','create_nonredundant_bedpe.py','prep_loops.R']:
        source(rep/'scripts'/f)
    for f in ['04_extract_native.R','08_extract_p13.R','10_build_loop_table.R']:
        source(loop.parent.parent/'scripts'/f)
    for age,tag in [('adult','250402-late_outputs'),('P13','250831-early_outputs')]:
        v=load_old(age,tag)
        v.to_csv(out/(age+'_candidates.tsv.gz'),sep='\t',index=False,compression={'method':'gzip','mtime':0})
    pd.DataFrame(manifest.items(),columns=['path','sha256']).to_csv(out/'inputs.tsv',sep='\t',index=False)
