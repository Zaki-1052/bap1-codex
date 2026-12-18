# investigations/dyads/site_counts.py
"""Join exact CG counts from both ages and local mm10 context to the previously fixed site panels."""
from conditional import *
import pysam,json

DATA=TMP/'site_counts'
DATA.mkdir(exist_ok=True,parents=True)
FIELDS=['num_mC','num_hmC','num_modC','num_C','num_total']


def mask_sequence(a,p):
    """Symmetric GC and CpG neighborhoods plus inner flanking nucleotide classes."""
    k=len(a)
    assert np.all((p>=51)&(p+52<=k))
    assert np.all((a[p]==67)&(a[p+1]==71))
    seq=np.full(256,-1,np.int8)
    seq[[65,67,71,84]]=np.arange(4)
    left=seq[a[p-1]];right=seq[a[p+2]]
    assert np.all((left>=-1)&(right>=-1))
    code=np.where((left<0)|(right<0),-1,np.minimum(4*left+right,(3-right)*4+3-left))
    at=np.arange(-50,52)
    gc=np.zeros(len(p),np.uint8)
    cg=np.zeros(len(p),np.uint8)
    ambiguous=np.zeros(len(p),np.uint8)
    for offset in at:
        q=a[p+offset]
        gc+=(q==67)|(q==71)
        if offset<51:cg+=(q==67)&(a[p+offset+1]==71)
        ambiguous+=(seq[q]<0)
    assert gc.min()>=2 and cg.min()>=1
    return code,gc,cg,ambiguous


def prepare(c,source,record,genome):
    counts=record.loc[c]
    tile=DATA/f'{c}.npz'
    q=[]
    for item in source[source.chrom.eq(c)].itertuples():
        path=FOLDER/f'{item.panel}_{c}_{item.window}.npz'
        assert hash_file(path)==item.sha256
        with np.load(path) as h:q.append(h['dyad'])
    loc=np.unique(np.concatenate(q))
    with np.load(C/f'{c}.npz') as src:
        ix=np.searchsorted(src['pos'],loc)
        assert np.array_equal(src['pos'][ix],loc)
        old=src['rates'][ix]
        assert (old>=0).all()
    all_counts=[]
    inputs=[]
    for j,stage in enumerate(['P12','adult']):
        f=W/'retained/quant'/stage/f'{c}.npz'
        if j==1:assert hash_file(f)==counts.sha256
        with np.load(f) as h:
            assert list(h['fields'])==FIELDS and list(h['sample_id'])==BIO.sample_id.tolist()[8*j:8*j+8]
            x=h['raw'][ix]
        all_counts.append(x)
        inputs.append(hash_file(f))
    y=np.concatenate(all_counts,axis=1)
    n=y[:,:,2]+y[:,:,3]
    valid=n.min(axis=1)>0
    assert (n[:,:8]>0).all()
    assert np.max(np.abs(1000*y[:,:8,:2]/n[:,:8,None]-old[:,:8]))<.501
    assert np.max(np.abs(1000*y[:,9::2,:2]/n[:,9::2,None]-old[:,9::2]))<.501
    safety=n.min(axis=1)>=5
    a=np.frombuffer(genome.fetch(c).upper().encode(),np.uint8)
    meta=mask_sequence(a,loc)
    payload=dict(pos=loc,context=meta[0],gc=meta[1],cg=meta[2],ambig=meta[3],counts=y)
    if y.max()<2**16:payload['counts']=y.astype('u2')
    t=tile.with_suffix('.partial.npz')
    np.savez_compressed(t,**payload)
    with np.load(t) as q:
        np.testing.assert_array_equal(y,q['counts'])
    t.replace(tile)
    return dict(chrom=c,positions=len(loc),lost=(~valid).sum(),min5=safety.sum(),sha256=hash_file(tile),
                P12=inputs[0],adult=inputs[1])


def main():
    source=read(TAB/'conditional_inputs.tsv')
    record=read(HERE.parent/'counts/results/aligned.tsv').set_index('chrom')
    log=[]
    with pysam.FastaFile(str(FA)) as genome:
        for c in AUTO:
            info=DATA/(c+'.json')
            if info.exists():
                q=json.loads(info.read_text())
                assert q['code']==hash_file(Path(__file__)) and q['sha256']==hash_file(DATA/(c+'.npz'))
                print('verified',c)
            else:
                q=prepare(c,source,record,genome)
                q['code']=hash_file(Path(__file__))
                info.write_text(json.dumps(q,indent=2,default=int))
            log.append(q)
            print(c,q['positions'],q['lost'],q['min5'],flush=True)
    write(pd.DataFrame(log),TAB/'sites_with_counts.tsv')


if __name__=='__main__':main()
