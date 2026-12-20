# investigations/discordance/code/measure.py
"""Profile each interval at identical CGs (all 16 pools) and separately matched CH sites."""
import sys,subprocess
from concurrent.futures import ThreadPoolExecutor
from time import monotonic
import h5py
import pysam
from regions import (ZONES, TAB, BIG, boundaries, sum_at, R, W, FA, AUTO,
                     LENGTHS, hash_file, pd, np, read, write)
from extract_ch import KEYS
from common import C

Q=R/'investigations/acquisition/results'
DEST=BIG/'profile'
LIB=read(Q/'libraries.tsv')
assert LIB.stage.tolist()==['P12']*8+['adult']*8
assert LIB.condition.tolist()==(['control']*4+['mutant']*4)*2
assert LIB.sex.tolist()==(['female']*2+['male']*2)*4
assert LIB.batch.tolist()==[3]*8+[1,2]*4
assert LIB.offset.tolist()==list(range(16))

def bases(chrom):
    report=read(Q/'tiles.tsv').set_index('chrom').loc[chrom]
    f=C/f'{chrom}.npz'
    assert hash_file(f)==report.grid
    with np.load(f) as h:
        assert h['sample_id'].tolist()==LIB.sample_id.tolist()
        pos=h['pos']
        ok=h['rates'].min(axis=(1,2))>=0
    data=[]
    for stage in ['P12','adult']:
        f=W/'retained/quant'/stage/f'{chrom}.npz'
        assert hash_file(f)==report[stage if stage=='adult' else 'p12']
        with np.load(f) as h:
            assert h['fields'].tolist()==['num_mC','num_hmC','num_modC','num_C','num_total']
            assert h['sample_id'].tolist()==LIB.loc[LIB.stage==stage,'sample_id'].tolist()
            data.append(h['raw'][:,:,:4])
    obs=np.concatenate(data,axis=1)
    den=obs[:,:,2]+obs[:,:,3]
    ok&=np.all(den>0,axis=1)
    assert ok.sum()==report.dyads
    assert np.all(obs.min()>=0) and (obs[:,:,:2].sum(2)<=obs[:,:,2]).all()
    return pos,pos[ok],obs[ok],den[ok]

def array_index(z,idx):
    x=z.searchsorted(idx)
    a,b,c,d=x.T
    return x,(b-a)+(d-c)

def ranged(arr,idx,den=None):
    cumul=np.empty(len(arr)+1,dtype='f8')
    cumul[0]=0
    np.cumsum(arr,dtype='f8',out=cumul[1:])
    val=sum_at(cumul,idx)
    if den is not None:
        val=np.divide(val,den,out=np.full_like(val,np.nan),where=den>0)
    return val.astype('f4')

def sequence(chrom,idx,all_pos,p,ind):
    with pysam.FastaFile(str(FA)) as fa:
        ref=np.frombuffer(fa.fetch(chrom).upper().encode(),dtype='S1')
    assert np.all((ref[all_pos]==b'C')&(ref[all_pos+1]==b'G'))
    source=W/'retained/masking'/f'{chrom}.npy'
    assert hash_file(source)==read(R/'investigations/masking/results/sequence.tsv').set_index('chrom').loc[chrom,'packed']
    mask=np.unpackbits(np.load(source),count=len(ref))
    nref=array_index(all_pos,idx)[1]
    def counts(x):
        # 50 bp prefix with exact, short edge corrections to avoid a full int64 chromosome.
        n=(len(x)+49)//50
        cum=np.r_[0,np.cumsum(np.add.reduceat(x,np.arange(0,len(x),50),dtype='i4'))]
        groups,inv=np.unique(idx,return_inverse=True)
        edge=cum[groups//50]
        for j in range(49):
            select=groups%50>j
            edge[select]+=x[groups[select]//50*50+j]
        return sum_at(edge,inv.reshape(idx.shape)).astype('i4')
    out={'nref':nref.astype('i4'),'readable':counts(mask),'readCG':ranged(mask[p]&mask[p+1],ind).astype('i4')}
    for key,base in [('nC',b'C'),('nG',b'G'),('nN',b'N')]:
        out[key]=counts(ref==base)
    return out

def cg(chrom,idx):
    all_pos,p,obs,den=bases(chrom)
    k,n=array_index(p,idx)
    out=sequence(chrom,idx,all_pos,p,k)
    out['nCG']=n.astype('i4')
    assert np.all(n<=out['nref'])
    good=(den.min(axis=1)>=5)
    out['nCG5']=ranged(good,k).astype('i4')
    for j in range(16):
        for f,key in enumerate(['M','H','T']):
            v=100.*obs[:,j,f]/den[:,j]
            out[key+str(j)]=ranged(v,k,n)
            if key=='T':
                out['T5_'+str(j)]=ranged(v*good,k,out['nCG5'])
        out['cov'+str(j)]=ranged(den[:,j],k)
        out['mod'+str(j)]=ranged(obs[:,j,2],k)
    return out

def ch(chrom,idx):
    out={}
    with h5py.File(BIG/f'{chrom}.h5','r') as h:
        assert h.attrs['chrom']==chrom
        for key in KEYS:
            k,n=array_index(h[key]['p'][:],idx)
            out['n'+key]=n.astype('i4')
            for gt in ['ctrl','mut']:
                out[key+'_'+gt]=ranged(100.*h[key][gt][:].astype(float),k,n)
    return out

def chromosome(chrom):
    start=monotonic()
    x=pd.read_parquet(TAB/'regions.parquet',filters=[('chrom','=',chrom)])
    idx=np.concatenate([boundaries(x,key) for key in ZONES])
    n=len(x)
    assert idx.shape==(len(ZONES)*n,4)
    assert idx.min()>=0 and idx.max()<=LENGTHS[chrom] and (np.diff(idx,axis=1)>=0).all()
    frame={'row':np.tile(x.row,len(ZONES)),'width':idx[:,1]-idx[:,0]+idx[:,3]-idx[:,2]}
    frame.update(cg(chrom,idx))
    frame.update(ch(chrom,idx))
    a=pd.DataFrame(frame)
    a['zone']=np.repeat(list(ZONES),n)
    # The regional denominator must be exactly the sum of the disjoint bands.
    for key in ['nref','readable','nCG','nCG5','readCG','nC','nG','nN','width']+['n'+c for c in KEYS]:
        z=a[key].to_numpy().reshape(len(ZONES),n)
        np.testing.assert_array_equal(z[:6].sum(axis=0),z[list(ZONES).index('region')])
    i=x.panel.eq('window').to_numpy()
    assert np.array_equal(x.n.to_numpy()[i],a.nCG.to_numpy()[:n][i])
    # Verify all 16 measurements in every previously studied 500 bp window.
    q=pd.read_parquet(W/'retained/acquisition/full_panel.parquet',columns=['chrom','start']+[f'total{j}' for j in range(16)],
                      filters=[('chrom','=',chrom)],use_threads=False)
    assert np.array_equal(q.start,x.start[i])
    for j in range(16):
        yy=a['T'+str(j)].to_numpy()
        np.testing.assert_allclose(q[f'total{j}'],yy[:n][i],rtol=1e-6,atol=1e-5)
    a.to_parquet(DEST/f'{chrom}.parquet',compression='zstd',index=False,row_group_size=n)
    print(chrom,'input windows',n,'elapsed',round(monotonic()-start,2))

def launch(c):
    subprocess.run([sys.executable,'-u',__file__,c],check=True)

def join():
    frames=[]
    for c in AUTO:
        f=DEST/f'{c}.parquet'
        frames.append(dict(chrom=c,sha256=hash_file(f),bytes=f.stat().st_size))
    write(pd.DataFrame(frames),TAB/'profile_files.tsv')
    for zone in ZONES:
        x=pd.concat([pd.read_parquet(DEST/f'{c}.parquet',filters=[('zone','=',zone)],use_threads=False)
                     for c in AUTO],ignore_index=True).sort_values('row').reset_index(drop=True)
        assert np.array_equal(x.row,np.arange(len(x)))
        x.drop(columns='zone').to_parquet(DEST/f'{zone}.parquet',compression='zstd',index=False)
        print(zone,len(x),x.nCG.median(),x.nCAC.median(),x.nCG.eq(0).sum(),x.nCAC.eq(0).sum())

if __name__=='__main__':
    DEST.mkdir(exist_ok=True)
    if len(sys.argv)>1:chromosome(sys.argv[1])
    else:
        with ThreadPoolExecutor(4) as pool:list(pool.map(launch,AUTO))
        join()
