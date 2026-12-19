# investigations/nanopore/bounded.py
"""Resume chromosome matrices from their logged hashes with a smaller space guard on bounded writes only."""
import argparse
import ast
import shutil
from time import monotonic
from data import TAB,DL,KEEP,TMP,PROJ,AUTO,pd,write,hash_file,profiles
from design import read_chrom
from moments import by_chrom,save,VERSIONS


def limit(needed):
    assert needed<=20*2**20
    # Primary Astra authorized the lower margin for small calculations (2026-12-19 01:47 UTC).
    free=shutil.disk_usage(KEEP).free
    sizes=sum(x.stat().st_size for directory in [DL,KEEP,TMP,PROJ] for x in directory.rglob('*') if x.is_file())
    if free<50*2**30+needed or sizes+needed>6*2**30:
        raise RuntimeError(f'bounded-write guard, {free} free, {sizes} in use, next {needed}')


def verified(log,stage):
    complete={}
    if not log:return complete
    for path in log:
        for line in path.read_text().splitlines():
            if ' done {' not in line:continue
            chrom,record=line.split(' done ',1)
            entry=ast.literal_eval(record[:record.rindex('}')+1])
            assert chrom in AUTO and chrom==entry['chrom']
            folder=KEEP/'moments'/stage
            assert hash_file(folder/f'{chrom}.npz')==entry['sha256']
            assert hash_file(folder/f'{chrom}.tsv')==entry['index']
            complete[chrom]=entry
    return complete


def main():
    from pathlib import Path
    p=argparse.ArgumentParser()
    p.add_argument('stage',choices=['specificity','support'])
    p.add_argument('--verified-log',type=Path,nargs='+')
    args=p.parse_args()
    stage=args.stage
    out=verified(args.verified_log,stage)
    profile=profiles()
    for chrom in AUTO:
        begin=monotonic()
        if chrom in out:
            print(chrom,'reused after verification',out[chrom],flush=True)
        else:
            d=read_chrom(chrom)
            meta,stats=by_chrom(chrom,d,profile,VERSIONS[stage])
            out[chrom]=save(chrom,stage,meta,stats,guard=limit)
            assert out[chrom]['bytes']<20*2**20
            print(chrom,'done',out[chrom],round(monotonic()-begin,2),flush=True)
            del d,meta,stats
    assert set(out)==set(AUTO)
    write(pd.DataFrame([out[c] for c in AUTO]),TAB/(stage+'_moments.tsv'))


if __name__=='__main__':main()
