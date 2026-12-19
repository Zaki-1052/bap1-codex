# investigations/sequence/prefix_pairs.py
"""Copy exactly N verified paired records from the intentionally partial ENA files."""
from gu_call import *
import gzip

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('run',choices=['SRR16892995','SRR13360092'])
    run_id=ap.parse_args().run
    rows=roster().query('run==@run_id and mate==1')
    r=next(rows.itertuples())
    paths=inputs(r)
    data=CACHE/'alignment'/run_id
    data.mkdir(exist_ok=True,parents=True)
    print('Writing',data,N,flush=True)
    for num,p in enumerate(paths,1):
        out=data/f'{run_id}_{num}.fq'
        with gzip.open(p,'rb') as f,out.open('wb') as o:
            for j in range(1,N+1):
                h=f.readline()
                name=h.split()[0]
                assert name==f'@{run_id}.{j}'.encode()
                seq=f.readline();sep=f.readline();q=f.readline()
                assert len(seq)==len(q)==152 and sep.startswith(b'+')
                o.writelines([name+b'\n',seq,sep,q])
        print(num,hash_file(out),out.stat().st_size,flush=True)
