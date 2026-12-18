# investigations/architecture/code/stream.py
"""Stream GSE246785 to small chronological and non-granule aggregates."""
from common import *
import gzip, io, ctypes as ct, time, tarfile, requests, json
from concurrent.futures import ThreadPoolExecutor

URL='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE246nnn/GSE246785/suppl/GSE246785_mouse.contacts_unisex.pairs.gz.tar.gz'
SIZE_BYTES=29511305995
STEP=64*1024**2

def chunk(lo):
    hi=min(lo+STEP,SIZE_BYTES)-1
    for attempt in range(6):
        try:
            r=requests.get(URL,headers={'Range':f'bytes={lo}-{hi}'},timeout=90,stream=True)
            with r:
                r.raise_for_status()
                assert r.headers['Content-Range']==f'bytes {lo}-{hi}/{SIZE_BYTES}'
                data=r.content
                assert len(data)==hi-lo+1
                return data
        except Exception as e:
            print('retry',lo,repr(e))
            if attempt==5: raise
            time.sleep(2**attempt)
class Stream(io.RawIOBase):
    def __init__(self,executor):
        self.prefetch={k:executor.submit(chunk,k) for k in range(0,3*STEP,STEP)}
        self.ex=executor
        self.i=0
        self.buf=memoryview(b'')
        self.sha=hashlib.sha256()
    def readable(self): return True
    def readinto(self,b):
        if not self.buf:
            if self.i>=SIZE_BYTES:return 0
            self.buf=memoryview(self.prefetch.pop(self.i).result())
            self.i+=len(self.buf)
            next_pos=self.i+2*STEP
            if next_pos<SIZE_BYTES:self.prefetch[next_pos]=self.ex.submit(chunk,next_pos)
            self.sha.update(self.buf)
        n=min(len(b),len(self.buf))
        b[:n]=self.buf[:n]
        self.buf=self.buf[n:]
        return n
def save_progress(rows,packed,colors,f):
    tmp=W/'stream_partial.npz'
    np.savez(tmp,colors=colors,ids=f.index.to_numpy('U'),**packed)
    tmp.replace(W/'stream_current.npz')
    pd.DataFrame(rows,columns=['id','unisex','cis','cis_aut','cis10k','cis10m']).to_csv(W/'stream_current.tsv',sep='\t',index=False)
def main():
    f=meta()
    print(f.groupby('pool').size())
    lib=ct.CDLL(str(T/'parse.so'))
    cols=[np.ctypeslib.ndpointer(t,flags='C_CONTIGUOUS') for t in ['i','i','d','i','d','i','I']]
    lib.count.argtypes=[ct.c_char_p,ct.c_int,*cols]
    lengths=LENGTH.to_numpy().astype('i')
    hdr=''.join(f'#chromosome: {c} {n}\n' for c,n in LENGTH.items()).encode()
    packed={k:np.zeros(N*(N+1)//2,'I') for k in f.pool.unique()}
    rows=[]
    started=time.time()
    colors=np.full((len(f),N),np.nan)
    ids=set()
    with ThreadPoolExecutor(3) as ex:
        raw=Stream(ex)
        with gzip.GzipFile(fileobj=io.BufferedReader(raw,buffer_size=1024**2)) as gz:
            with tarfile.open(fileobj=gz,mode='r|',bufsize=1024**2) as arc:
                for m in arc:
                    if not m.isfile(): continue
                    name=Path(m.name).name.removesuffix('.contacts_unisex.pairs.gz')
                    assert name not in ids
                    ids.add(name)
                    if name not in f.index:continue
                    ix=f.index.get_loc(name)
                    pool=f.pool.iloc[ix]
                    data=gzip.decompress(arc.extractfile(m).read())
                    h,sep,body=data.partition(b'#columns: readID chr1 pos1 chr2 pos2 strand1 strand2\n')
                    assert sep and hdr in h, (name,h[:850])
                    count=np.zeros(N,'i')
                    sums=np.zeros(N,'d')
                    tot=np.zeros(5,'i')
                    err=lib.count(body,len(body),OFF,lengths,CPG,count,sums,tot,packed[pool])
                    if err:raise ValueError((name,err,body[:100]))
                    colors[ix,count>0]=sums[count>0]/count[count>0]
                    rows.append((name,*tot))
                    if len(rows)%1200==0:save_progress(rows,packed,colors,f)
                    if len(rows)%100==0 or len(rows)==1:
                        print(len(rows),name,tot,tot[4]/tot[3],f.ultra.iloc[ix],round(time.time()-started,1))
            while gz.read(1024**2): pass
        assert raw.i==SIZE_BYTES and not raw.buf
        print(URL,SIZE_BYTES,raw.sha.hexdigest())
    save_progress(rows,packed,colors,f)
    archive=pd.DataFrame(dict(id=sorted(ids)))
    archive['used']=archive.id.isin(f.index)
    archive['in_s4']=archive.id.isin(pd.read_excel(D/'NIHMS1985639-supplement-Table_S4.xlsx')['cell name'])
    write(archive,'archive_members.tsv.gz')
    print('archive:',len(ids),'passing:',len(rows),'missing passing:',sorted(set(f.index)-ids),
          'outside S4:',archive.loc[~archive.in_s4,'id'].tolist()[:20])
    print(archive.groupby(['used','in_s4']).size())
    assert raw.sha.hexdigest()=='bb3faab1b0d77ddeb71ba43c24e518739f2421135c12ed8970146d4fda7c633f'
    assert not(set(f.index)-ids) and len(rows)==len(f)
    res=pd.DataFrame(rows,columns=['id','unisex','cis','cis_aut','cis10k','cis10m']).set_index('id').join(f)
    res['ultra_diff']=res.cis10m/res.cis10k-res.ultra
    print(res.ultra_diff.describe(),(res.unisex-res.pairs).describe())
    for k,v in packed.items():
        assert v.sum()==res.loc[res.pool==k,'unisex'].sum()
    np.savez(W/'pooled.npz',**packed)
    np.savez(W/'calculated.npz',colors=colors,ids=f.index.to_numpy('U'))
    write(res.reset_index(),'pair_checks.tsv.gz')
if __name__=='__main__':main()
