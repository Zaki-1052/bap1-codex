# investigations/tet_reference/code/read_prefix.py
"""Public ENA read-1 subsample. Prefixes intentionally end inside a gzip stream."""
from common import *
from concurrent.futures import ThreadPoolExecutor
import urllib.request, zlib, time, argparse, os

U=W/'downloads/tet_reference'
def fetch(row,size):
    file=U/(row.run_accession+'.prefix')
    url='https://'+row.fastq_ftp.split(';')[0]
    partial=file.with_suffix('.incomplete')
    if not file.exists():
        # Content-Range and original total must agree across chunks.
        for attempt in range(5):
            try:
                while not partial.exists() or partial.stat().st_size<size:
                    offset=partial.stat().st_size if partial.exists() else 0
                    end=min(size,offset+60000000)-1
                    print(time.ctime(),row.run_accession,offset,end,flush=True)
                    with urllib.request.urlopen(urllib.request.Request(url,headers={'Range':f'bytes={offset}-{end}'}),timeout=100) as r:
                        assert r.status==206 and r.headers['Content-Range']==f'bytes {offset}-{end}/'+row.fastq_bytes.split(';')[0],r.headers
                        with open(partial,'ab') as out:
                            while block:=r.read(500000):out.write(block)
                    assert partial.stat().st_size==end+1
                break
            except Exception as err:
                print('Retry',row.run_accession,repr(err),flush=True)
                if attempt==4:raise
                time.sleep(15)
        os.rename(partial,file)
    assert file.stat().st_size==size
    with open(file,'rb') as f:
        probe=zlib.decompressobj(31).decompress(f.read(5000))
        assert probe.startswith(('@'+row.run_accession+'.1 ').encode()),probe[:60]
    return dict(run=row.run_accession,source=url,prefix_bytes=size,sha256=hash_file(file))

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--size',type=int,default=360_000_000)
    ap.add_argument('--runs',nargs='+',default=['SRR13665299','SRR13665300','SRR13665291','SRR13665297'])
    args=ap.parse_args()
    table=read(U/'fastq.tsv').merge(read(U/'accession.tsv'))
    pending=table.set_index('run_accession').loc[args.runs].reset_index()
    print(pending.to_string())
    with ThreadPoolExecutor(2) as pool:
        rows=list(pool.map(lambda r:fetch(r,args.size),pending.itertuples()))
    write(pd.DataFrame(rows),R/'investigations/tet_reference/results/prefixes.tsv')
