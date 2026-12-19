#!/usr/bin/env python
# research/investigations/perturbation_rna/coverage_tracks.py
"""Integrate released aggregate RNA-seq bigWigs over fixed GENCODE gene features."""
from pathlib import Path
import argparse
import hashlib
import json
import os
import shutil
import subprocess
import numpy as np
import pandas as pd
import pyBigWig
import requests

HERE=Path(__file__).resolve().parent
OUT=HERE/"results"
DOWNLOAD=Path(os.environ["WORK"])/"downloads/perturbation_rna"
SOURCES=HERE.parent/"nuclear/results/series_sources.tsv"
TILE=10_000_000
SEED=1307


def integral(points, intervals, weighted):
    starts,ends,values=intervals
    weight=values if weighted else np.ones(len(starts),dtype=float)
    lengths=ends-starts
    prefix=np.concatenate([[0.0],np.cumsum(lengths*weight)])
    index=np.searchsorted(starts,points,side="right")-1
    valid=index>=0
    safe=np.maximum(index,0)
    partial=np.clip(points-starts[safe],0,lengths[safe])*weight[safe]
    return np.where(valid,prefix[safe]+partial,0.0)


def retrieve(source,path):
    response=requests.head(source,allow_redirects=True,timeout=(20,60))
    response.raise_for_status()
    size=int(response.headers["Content-Length"])
    if path.is_file() and path.stat().st_size>size:
        raise RuntimeError(f"Unexpected existing size {path}")
    if not path.is_file() or path.stat().st_size!=size:
        if shutil.disk_usage(path.parent).free<62*1024**3:
            raise RuntimeError("Insufficient global disk reserve")
        command=["curl","--fail","--silent","--show-error","--location",
                 "--retry","3","--continue-at","-","--max-time","1800",
                 "--connect-timeout","30","--output",str(path),source]
        print(" ".join(command),flush=True)
        subprocess.run(command,check=True)
    assert path.stat().st_size==size
    with path.open("rb") as handle:
        digest=hashlib.file_digest(handle,"sha256").hexdigest()
    return size,digest


def quantify(path,regions):
    totals=np.zeros(len(regions),dtype=float)
    covered=np.zeros(len(regions),dtype=np.int64)
    rng=np.random.default_rng(SEED)
    with pyBigWig.open(str(path)) as bw:
        header=bw.header()
        assert header["minVal"]>=0
        chromosomes=bw.chroms()
        for chrom,sub in regions.groupby("chrom",sort=False):
            assert chrom in chromosomes
            a=sub.start.to_numpy()
            b=sub.end.to_numpy()
            assert b.max()<=chromosomes[chrom]
            for tile_start in range(0,chromosomes[chrom],TILE):
                tile_end=min(tile_start+TILE,chromosomes[chrom])
                local=(a<tile_end)&(b>tile_start)
                if not local.any():
                    continue
                segments=bw.intervals(chrom,tile_start,tile_end)
                if not segments:
                    continue
                signal=np.asarray(segments,dtype=float)
                starts=np.maximum(signal[:,0].astype(np.int64),tile_start)
                ends=np.minimum(signal[:,1].astype(np.int64),tile_end)
                values=signal[:,2]
                assert np.isfinite(values).all() and (values>=0).all() and (ends>starts).all()
                assert (ends[:-1]<=starts[1:]).all()
                intervals=starts,ends,values
                lo=np.maximum(a[local],tile_start)
                hi=np.minimum(b[local],tile_end)
                sum_signal=integral(hi,intervals,True)-integral(lo,intervals,True)
                sum_covered=integral(hi,intervals,False)-integral(lo,intervals,False)
                if (sum_signal<-1e-6).any():
                    raise RuntimeError("Negative integrated signal")
                totals[sub.index.to_numpy()[local]]+=np.maximum(sum_signal,0)
                covered[sub.index.to_numpy()[local]]+=sum_covered.astype(np.int64)
            print(path.name,chrom,len(sub),flush=True)
        # Independently check interval sums against the library's exact statistics.
        indices=rng.choice(len(regions),size=80,replace=False)
        for index in indices:
            r=regions.iloc[index]
            exact=bw.stats(r.chrom,int(r.start),int(r.end),type="sum",exact=True)[0]
            exact=0 if exact is None else exact
            if not np.isclose(exact,totals[index],rtol=1e-6,atol=.01):
                raise RuntimeError(f"Integral disagrees with pyBigWig: {r.to_dict()} {exact} {totals[index]}")
    result=regions.copy()
    result["area"]=totals
    result["covered"]=covered
    result["length"]=result.end-result.start
    assert (result.covered<=result.length).all()
    output=result.groupby(["gene_id","feature"],sort=False).agg(
        area=("area","sum"),covered=("covered","sum"),length=("length","sum")).reset_index()
    output["mean_signal"]=output.area/output.length
    return output,header


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assay",choices=["FANS","TRAP"])
    parser.add_argument("--name")
    args=parser.parse_args()
    sources=pd.read_table(SOURCES)
    names=sources.loc[sources.name.str.contains("RNAseq_FANS|RNAseq_TRAP",na=False)].copy()
    if args.assay:
        names=names.loc[names.name.str.contains("RNAseq_"+args.assay)]
    if args.name:
        names=names.loc[names.name.eq(args.name)]
    if names.empty:
        raise ValueError("No matched released tracks")
    regions=pd.read_table(OUT/"coverage_intervals.tsv.gz")
    dest=OUT/"coverage"
    dest.mkdir(exist_ok=True)
    for row in names.itertuples(index=False):
        filename=row.name
        label=filename.removesuffix(".bigwig")
        result_path=dest/f"{label}.tsv.gz"
        marker=dest/f"{label}.json"
        path=DOWNLOAD/filename
        if marker.is_file():
            state=json.loads(marker.read_text())
            with result_path.open("rb") as handle:
                assert hashlib.file_digest(handle,"sha256").hexdigest()==state["result_sha256"]
            continue
        size,digest=retrieve(row.source,path)
        frame,header=quantify(path,regions)
        frame.to_csv(result_path,sep="\t",index=False)
        with result_path.open("rb") as handle:
            result_hash=hashlib.file_digest(handle,"sha256").hexdigest()
        state=dict(source=row.source,filename=filename,bytes=size,sha256=digest,
                   header=header,exact_random_intervals_verified=80,result_sha256=result_hash)
        tmp=marker.with_suffix(".partial")
        tmp.write_text(json.dumps(state,indent=2))
        tmp.replace(marker)
        # The full track is publicly reproducible and its exact checksum is retained.
        path.unlink()
        print("complete",state,flush=True)


if __name__=="__main__":
    main()
