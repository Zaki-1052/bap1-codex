# investigations/tet_reference/code/check_run.py
"""Independent bit decoding, duplicate grouping and empirical matched-strand checks."""
from full_counts import *
from raw import RUNS,calls
import re
def main(run):
    info=read(O/'ncbi_runs.tsv').set_index('run').loc[run]
    n=int(info.spots)
    log=(T/'logs'/('stream_'+run[-3:]+os.environ.get('LOG_TAG','')+'.log')).read_text()
    assert re.search(r'^exit 0 ',log,re.M)
    label='wt' if 'WT' in info.experiment_title else 'tk'
    mark='m' if 'OxBS-Seq' in info.experiment_title else 's'
    if run in RUNS:
        d=calls(run);v=d.loc[np.fromfile(K/f'{run}.strict','u1')>0]
    matches=[]
    rows=[]
    hitcounts={k:dict(hits=0,paired=0) for k in [0,1]}
    for num,ch in enumerate(AUTO,1):
        pth=TMP/(run+'.calls')/(ch+'.ev')
        x=np.fromfile(pth,dtype='<u4').reshape(-1,2)
        # Re-read as pairs of 32-bit words, independently regroup by coordinates.
        rec=pd.DataFrame(dict(pos=x[:,1],strand=x[:,0]//2**31,mate=x[:,0]//2**30%2,off=x[:,0]//2**25%32,span=x[:,0]//2**15%1024,y=x[:,0]//1024%2))
        for j in [0,1]:
            sub=rec.mate.eq(j)
            hitcounts[j]['hits']+=int(sub.sum())
            hitcounts[j]['paired']+=int((sub&rec.span.gt(0)).sum())
        matched=0
        if run in RUNS:
            expected=v[v.chr==num].copy()
            expected['off']=expected.offset-25
            cols=['pos','strand','off','y']
            obs=rec[rec.mate==0][cols].iloc[:len(expected)]
            assert np.array_equal(expected[cols],obs),(ch,expected[cols].head(),obs.head())
            matched=len(obs)
        # A distinct group-by path verifies deduplication on the first and last autosome.
        with np.load(K/'full'/run/f'{ch}.npz') as f:
            r1=f['r1']
            r2=f['r2']
        with np.load(K/f'{ch}.npz') as f:
            p=f['p'];raw=f['raw']
        if num in [1,19]:
            test=rec[rec.span>0].drop_duplicates(['pos','strand','mate','off','span'])
            for mate,obs in enumerate([r1,r2]):
                check=test[test.mate==mate].groupby(['pos','strand']).y.agg(['sum','size']).reset_index()
                ix=2*np.searchsorted(p,check.pos)+check.strand
                assert np.array_equal(obs[ix,1],check['sum']) and np.array_equal(obs[ix,0],check['size']-check['sum'])
                assert obs.sum()==check['size'].sum()
        for k,ref in enumerate(['p0','p7','wt','tk']):
            if ref not in ['wt','tk']:continue
            y=raw[:,:,k,0] if mark=='m' else raw[:,:,k].sum(2)
            for mate,a in enumerate([r1,r2]):
                den=a.sum(1)
                use=(den>0)&np.isfinite(y).all(1).repeat(2)
                obs=a[use,1]/den[use]
                z=y.ravel()[use]
                opp=y[:,::-1].ravel()[use]
                matches.append(dict(run=run,chrom=ch,mate=mate+1,reference=ref,channel=mark,n=len(obs),same_mad=np.abs(z-obs).mean(),opp_mad=np.abs(opp-obs).mean(),raw_mean=obs.mean(),estimate=z.mean(),same_r=np.corrcoef(z,obs)[0,1],opp_r=np.corrcoef(opp,obs)[0,1]))
        rows.append(dict(run=run,chrom=ch,matched_prefix=matched,paired_r1=r1.sum(),paired_r2=r2.sum(),bytes=pth.stat().st_size,grid_sha256=hash_file(K/'full'/run/f'{ch}.npz')))
    for j in [0,1]:
        q=hitcounts[j]
        assert re.search(fr'{run} mate {j+1} {n} spots .* {q["hits"]} exact {q["paired"]} paired',log)
    a=pd.DataFrame(rows)
    b=pd.DataFrame(matches)
    print(a[['matched_prefix','paired_r1','paired_r2','bytes']].sum())
    print(b.groupby(['mate','reference'])[['same_mad','opp_mad','same_r','opp_r']].mean())
    assert (b[b.reference==label].same_r>b[b.reference==label].opp_r).all()
    write(a,O/f'{run}_grid.tsv')
    write(b,O/f'{run}_check.tsv')
if __name__=='__main__':main(sys.argv[1])
