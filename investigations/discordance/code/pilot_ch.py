# investigations/discordance/code/pilot_ch.py
"""Male pilot EM and WGBS comparisons on common CAC and CC sites at the spatial panel."""
import sys, subprocess
import h5py
from concurrent.futures import ThreadPoolExecutor
from regions import TAB,W,BIG,read,write,boundaries,AUTO,sum_at,pd,np,hash_file
from measure import array_index,ranged
from panels import MAIN

PILOT=W/'retained/noncg/pilot'
DEST=BIG/'pilot'
SID=['ctrl_3139','ctrl_3200','mut_3391','mut_3201']
CONTEXT={'CAC':[1],'CC':[4,5,6,7]}
PAIRS=[(0,2),(1,3),(0,3),(1,2),(0,1,2,3)]

def matched(chrom):
    reg=pd.read_parquet(TAB/'panel.parquet',filters=[('chrom','=',chrom)])
    idx=np.concatenate([boundaries(reg,z) for z in MAIN])
    result=[]
    with h5py.File(BIG/f'{chrom}.h5','r') as deep,h5py.File(PILOT/f'{chrom}.h5','r') as pilot:
        assert np.array_equal(np.array(pilot.attrs['contexts'])[[1,4,5,6,7]],['CAC','CCA','CCC','CCG','CCT'])
        for method in ['emseq','wgbs']:
            # Select the same positions in a specified pilot pair, both deep tracks,
            # or all four pilot mice. Coverage filtering is genotype-symmetric.
            sources=[pilot[method+'_'+k] for k in SID]
            for context,codes in CONTEXT.items():
                pp=deep[context]['p'][:]
                val=np.full((len(pp),4),np.nan,'f4')
                for j,h in enumerate(sources):
                    ok=np.isin(h['c'][:],codes)
                    p=h['p'][:][ok]
                    assert np.all(np.diff(p)>0)
                    ix=pp.searchsorted(p)
                    valid=(ix<len(pp))&(pp[np.minimum(ix,len(pp)-1)]==p)
                    val[ix[valid],j]=h['v'][:][ok][valid]
                deep_values=[deep[context][k][:] for k in ['ctrl','mut']]
                for pair in PAIRS:
                    mask=np.all(np.isfinite(val[:,pair]),axis=1)
                    ix,n=array_index(pp[mask],idx)
                    out=dict(row=np.tile(reg.row,len(MAIN)),zone=np.repeat(MAIN,len(reg)),context=context,
                             method=method,pair=''.join(str(j) for j in pair),n=n.astype('i4'))
                    for j in pair:out[SID[j]]=ranged(val[mask,j],ix)
                    for j,k in enumerate(['ctrl','mut']):out['deep_'+k]=ranged(deep_values[j][mask],ix)
                    result.append(pd.DataFrame(out))
    f=pd.concat(result,ignore_index=True)
    f.to_parquet(DEST/f'{chrom}.parquet',compression='zstd',index=False)
    print(chrom,len(f),'rows',len(reg),'entries',flush=True)

def launch(chrom):
    subprocess.run([sys.executable,'-u',__file__,chrom],check=True)
if __name__=='__main__':
    DEST.mkdir(exist_ok=True)
    if len(sys.argv)>1:matched(sys.argv[1])
    else:
        with ThreadPoolExecutor(4) as pool:list(pool.map(launch,AUTO))
        meta=[]
        for c in AUTO:
            f=DEST/f'{c}.parquet'
            meta.append(dict(chrom=c,sha256=hash_file(f),bytes=f.stat().st_size,
                             input=hash_file(PILOT/f'{c}.h5')))
        write(pd.DataFrame(meta),TAB/'pilot_files.tsv')
