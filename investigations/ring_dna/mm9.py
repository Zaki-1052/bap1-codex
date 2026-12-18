# investigations/ring_dna/mm9.py
"""Recover mm9 autosomal CpG positions and prepare matched mm10 dyads for reciprocal liftOver."""
from fetch import *
import tarfile,time
from urllib.parse import urlparse

def retrieve_fasta():
    row,=select('mm9')
    name=SITE/row['file']
    temp=name.with_suffix('.partial')
    url=row['url']
    probe=requests.get(url,headers={'Range':'bytes=0-4095','Accept-Encoding':'identity'},timeout=(20,40),stream=True)
    probe.raise_for_status()
    print('probe',probe.status_code,probe.headers.get('Content-Range'),flush=True)
    assert probe.status_code==206 and probe.headers['Content-Range'].startswith('bytes 0-4095/')
    probe.close()
    size=int(probe.headers['Content-Range'].split('/')[-1])
    print(row,size,flush=True)
    if not name.is_file():
        retries=0
        while (temp.stat().st_size if temp.exists() else 0)<size:
            start=temp.stat().st_size if temp.exists() else 0
            end=min(start+64*1024**2,size)-1
            try:
                with requests.get(url,headers={'Range':f'bytes={start}-{end}','Accept-Encoding':'identity'},stream=True,timeout=(30,90)) as s:
                    s.raise_for_status()
                    assert s.status_code==206 and s.headers['Content-Range']==f'bytes {start}-{end}/{size}'
                    with temp.open('ab') as h:
                        for piece in s.iter_content(chunk_size=256*1024):h.write(piece)
                assert temp.stat().st_size==end+1
                print('range OK',start,end,size,flush=True)
                retries=0
            except requests.RequestException as err:
                retries+=1
                print(str(err)[:400],flush=True)
                if retries==5:raise
                time.sleep(2**retries)
    f=name if name.exists() else temp
    assert f.stat().st_size==size
    with f.open('rb') as h:assert hashlib.file_digest(h,'md5').hexdigest()==row['md5_expected']
    if not name.exists():temp.replace(name)
    write(pd.DataFrame([{**row,'size':size,'sha256':hash_file(name)}]),TAB/'mm9_checks.tsv')
    return name


def site_list(archive):
    lengths=read(Path(os.environ.get('MM9_SIZES','/home/ubuntu/cutruntools/assemblies/chrom.mm9/mm9.chrom.sizes')),
                 header=None,index_col=0)[1].to_dict()
    rows=[]
    with tarfile.open(archive,mode='r|gz') as h:
        for member in h:
            chrom=Path(member.name).stem
            if chrom not in AUTO:continue
            assert member.isfile()
            with h.extractfile(member) as f:
                assert f.readline().decode().split()[0]=='>'+chrom
                x=np.frombuffer(f.read().upper().replace(b'\n',b''),dtype='u1')
            assert len(x)==lengths[chrom]
            locs=np.flatnonzero((x[:-1]==67)&(x[1:]==71)).astype('i4')
            p=KEEP/f'{chrom}_mm9.npy'
            np.save(p,locs,allow_pickle=False)
            rec=dict(chrom=chrom,length=len(x),cgs=len(locs),digest=hash_file(p))
            rows.append(rec)
            print(rec,flush=True)
    assert sorted(a['chrom'] for a in rows)==sorted(AUTO)
    write(pd.DataFrame(rows),TAB/'mm9_sites.tsv')


def target():
    for chrom in AUTO:
        with np.load(C/f'{chrom}.npz') as g:
            p=g['pos'][np.all(g['rates']>=0,axis=(1,2))]
        assert p.dtype==np.int32 and np.all(np.diff(p)>0)
        out=KEEP/f'{chrom}_target.bin'
        if out.is_file():np.testing.assert_array_equal(p,np.fromfile(out,dtype='<i4'))
        else:
            with out.open('wb') as f:p.astype('<i4').tofile(f)
        print('mm10',chrom,len(p),flush=True)


if __name__=='__main__':
    target()
    site_list(retrieve_fasta())
