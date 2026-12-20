# reviews/synthesis_partner_check/code/cytosines.py
"""Reconstruct DNA assays from the two integer arrays and the common support criterion."""
from common import *
from concurrent.futures import ThreadPoolExecutor

SAMPLES=table(R/'investigations/acquisition/results/libraries.tsv')
CHECK=table(R/'investigations/acquisition/results/tiles.tsv').set_index('chrom')
GRID=table(CONT/'grid.parquet')
PEAK=table(CONT/'peaks.parquet')
MIRROR=table(CONT/'mirrors.parquet')
ANCHORS=table(MM/'mirror_anchors.tsv.gz')

def raw(chrom,kind):
    path=source(W/'retained'/kind/(chrom+'.npz'))
    assert SOURCES[path]==CHECK.loc[chrom,'grid' if kind=='cg' else kind.split('/')[-1].lower()]
    return np.load(path)

def run(chrom):
    with raw(chrom,'cg') as data:
        pos=data['pos']
        keep=(data['rates']>=0).all(axis=(1,2))
        assert data['sample_id'].tolist()==SAMPLES.sample_id.tolist()
    q=[]
    for st in ['P12','adult']:
        with raw(chrom,'quant/'+st) as arrays:
            a=arrays['raw']
            assert arrays['sample_id'].tolist()==SAMPLES.sample_id[SAMPLES.stage==st].tolist()
            assert arrays['fields'].tolist()==['num_mC','num_hmC','num_modC','num_C','num_total']
            assert not np.any(a[:,:,0]+a[:,:,1]>a[:,:,2])
            keep&=(a[:,:,2]+a[:,:,3]).min(axis=1)>0
            q.append(a)
    assert keep.sum()==CHECK.loc[chrom,'dyads']
    grid=GRID[GRID.chrom==chrom]
    peaks=PEAK[PEAK.chrom==chrom]
    mirror=MIRROR[MIRROR.chrom==chrom]
    anchor=ANCHORS[(ANCHORS.chrom==chrom)&ANCHORS.peak.isin(peaks.peak)]
    bx=pos[keep]//5000
    common=pos[keep]
    n=grid.start.to_numpy()//5000
    counts=np.bincount(bx)
    assert np.array_equal(counts[n],grid.n)
    check=[]
    for prefix,group,cols in [('same_',mirror,'pos1'),('other_',mirror,'pos2'),('anchor_',anchor,'anchor')]:
        idx=common.searchsorted(group[cols])
        assert np.array_equal(common[idx],group[cols])
        ix=pd.Index(peaks.peak).get_indexer(group.peak)
        assert np.min(ix)>=0 and np.array_equal(np.bincount(ix),peaks.n_anchor if prefix=='anchor_' else peaks.n_pairs)
        check.append((prefix,ix,idx))
    errors=[]
    # Effective read depth of each equal-position mean under binomial sampling,
    # n_sites^2 / sum(1 / depth_site), used only as a precision diagnostic.
    eff={}
    for j in range(16):
        sample=q[j//8][keep,j%8]
        den=sample[:,2]+sample[:,3]
        assert np.min(den)>0
        if j>=8:
            eff[j]=counts[n]**2/np.bincount(bx,weights=1./den)[n]
        for k,tag in enumerate('MHT'):
            z=100.*sample[:,k]/den
            est=np.bincount(bx,weights=z)[n]/counts[n]
            err=abs(est-grid[tag+str(j)].to_numpy()).max()
            errors.append(err)
            for prefix,ix,idx in check:
                est=np.bincount(ix,weights=z[idx])/np.bincount(ix)
                err=abs(est-peaks[prefix+tag+str(j)].to_numpy()).max()
                errors.append(err)
    assert max(errors)<.00002
    out=grid[['chrom','start','n']].copy()
    out['effective_minimum']=np.min(np.array(list(eff.values())),axis=0)
    rec=dict(chrom=chrom,common=len(common),grid=len(grid),n_GRID=grid.n.sum(),n_anchor=len(anchor),n_pairs=len(mirror),
             compared=48*(len(grid)+3*len(peaks)),max_difference=max(errors))
    print(rec,flush=True)
    return out,rec

if __name__=='__main__':
    assert SAMPLES.offset.tolist()==list(range(16))
    with ThreadPoolExecutor(2) as pool: info=list(pool.map(run,AUTOS))
    values=pd.concat([k for k,_ in info],ignore_index=True)
    assert values[['chrom','start']].equals(GRID[['chrom','start']])
    write([r for _,r in info],'dna_check.tsv')
    write(values,'depth.tsv.gz')
    report('dna_check')
