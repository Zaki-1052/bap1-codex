# investigations/tet_reference/code/test_direct.py
"""Synthetic unit cases only. No experimental data are replaced."""
from direct_summary import *
from numpy.testing import assert_allclose
from tempfile import TemporaryDirectory
import direct as directLib
import direct_summary as summaryLib

def known():
    # Three CpG dyads, one WT2 measured only on the opposite strand there.
    n=np.array([[10]*6,[10]*6,[10]*4+[0]*2,[0]*4+[10]*2,[10]*6,[0]*6],int)
    c=np.array([[5,8,2,7,4,6],[5,8,2,7,4,6],[5,8,2,7,0,0],[0,0,0,0,4,6],[5,8,2,7,4,6],[0]*6],int)
    ref=np.tile([.4,.3],(6,1))
    results=pd.DataFrame(sites(c,n,ref,ref,ref))
    assert results.n.tolist()==[3,3,3,3,3,3]
    for label,g in results.groupby('support'):
        y,meta=strict(pd.concat([g.assign(chrom=ch) for ch in AUTO]))
        if label in ['strand6','dyad6']:
            assert_allclose(y['vs_mean','h'],-5)
            assert_allclose(y['vs_WT1','h'],-20)
            assert_allclose(y['vs_WT2','h'],10)
        else:
            assert_allclose(y['vs_comparator','h'],{'dyad4_pool':-5,'dyad4_pool_depth2':-5,'dyad4_wt1':-20,'dyad4_wt2':10}[label])
    print('Known molecule contrast signs and weighting checked.')

def pipeline():
    with TemporaryDirectory(dir=W/'scratch/tet_reference') as tmp:
        # Artificial coverage variation creates misleading raw BS and oxBS
        # mean changes. Exact dyads and matched strata should remove it.
        frames=[];sites_out=[]
        ref=np.array([[.20,.20],[.60,.20]]*20)
        for chrom in AUTO:
            n=np.tile([10,10,10,10,10,10],(40,1))
            n[::2,1]=100
            c=(n*ref[:,0,None]).round().astype(int)
            c[:,1::2]=(n[:,1::2]*ref.sum(1)[:,None]).round().astype(int)
            groups=[(('example','gene'),np.arange(20))]
            out,bs=details(chrom,None,groups,'r1',n,c,ref,ref,ref,np.zeros(40,int))
            frames.append(out);sites_out.append(bs)
        a=pd.concat(frames)
        z={m:r for m,r,s in binned(a)}
        assert z['none_none']['vs_mean','h'][0]<-10
        for method in ['p7_none','p7_p7','none_p7']:
            assert_allclose(z[method]['vs_mean','h'],0,atol=1e-8)
        summaryLib.O=Path(tmp)
        a.to_parquet(Path(tmp)/'direct_bins_check.parquet')
        write(pd.concat(sites_out),Path(tmp)/'direct_position_sums_check.tsv.gz')
        summaryLib.main('_check')
        res=read(Path(tmp)/'direct_contrasts_check.tsv.gz')
        assert len(res)>50
        print('Known unequal-coverage example and combined summary verified.')
if __name__=='__main__':
    known()
    pipeline()
