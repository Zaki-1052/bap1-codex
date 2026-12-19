# reviews/strand_biology/tet_boundary.py
"""Check the small CGI-boundary discrepancy using the two intersections in classify_CGI.py."""
import argparse
import hashlib
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import pysam
from tet_panel import reverse, slopes


def run(args):
    df = pd.read_csv(args.counts, sep="\t").query("assay=='WGBS' and scope=='expanded_nonCGI'")
    counts = df.groupby(["gsm", "hexamer"])[["calls", "protected"]].sum()
    ref = pysam.FastaFile(str(args.ref))
    islands = pd.read_csv(args.store/"CpG_Il_mm10.bed", sep="\t", names=["chrom","start","end"],
                          dtype={"chrom":str})
    boundaries = {}
    for chrom, bed in islands.groupby("chrom"):
        # One half-open region [a,b) masks zero-width p interpreted as [p-1,p+1)
        # for p = a,...,b. A second overlap using these calls can mask a-1 and b+1.
        blocked = set()
        edges = set(bed.start-1) | set(bed.end+1)
        bounds = np.array(sorted(edges))
        for a,b in zip(bed.start,bed.end,strict=True):
            blocked.update(bounds[bounds.searchsorted(a):bounds.searchsorted(b, "right")])
        boundaries[chrom] = (np.sort(bed.start),np.sort(bed.end),sorted(edges-blocked))
    rows = []
    manifest = pd.read_csv(args.manifest,sep="\t").query("assay=='WGBS'")
    for sample in manifest.itertuples():
        raw = args.store / sample.name
        assert hashlib.sha256(raw.read_bytes()).hexdigest() == sample.sha256
        d = pd.read_csv(raw, sep="\t",skiprows=1,header=None,
                        usecols=[2,3,4], dtype={2:str,3:np.int64,4:str})
        for chrom, data in d.groupby(2):
            if chrom not in boundaries:
                continue
            start,end,edges = boundaries[chrom]
            p = data[3].to_numpy()
            intersects = start.searchsorted(p, "right") > end.searchsorted(p, "left")
            possible = data[data[3].isin(edges)]
            if not len(possible):
                continue
            neighbors = set(p[intersects])
            for _,loc,call in possible.itertuples(index=False, name=None):
                if not (loc-1 in neighbors or loc+1 in neighbors):
                    continue
                bases = ref.fetch("chr"+chrom,loc-4,loc+3)
                word = bases[1:] if bases[3]=="C" else reverse(bases[:-1])
                if word[2:4] != "CG":
                    continue
                rows.append(dict(gsm=sample.gsm,chrom=chrom,p=loc,hexamer=word,class_Z=call))
                counts.loc[(sample.gsm,word),"calls"] -= 1
                counts.loc[(sample.gsm,word),"protected"] -= int(call=="Z")
        print(sample.gsm,"cumulative candidate changes",len(rows),flush=True)
    pd.DataFrame(rows).to_csv(args.out,sep="\t",index=False,mode="x")
    vals = (100*counts.protected/counts.calls).unstack("gsm")
    early = manifest.loc[manifest.hour==6,"gsm"]
    late = manifest.loc[manifest.hour==18,"gsm"]
    own = (vals[late].mean(axis=1)-vals[early].mean(axis=1))/12
    published = pd.DataFrame.from_dict(slopes(args.raw),orient="index").non_CGI_84
    residual = (own-published).abs()
    print("matched",int((residual<1e-7).sum()),"of",len(own),"max residual",residual.max())
    print(residual[residual>1e-7].to_string())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("store","manifest","ref","counts","raw","out"):
        p.add_argument(name,type=Path)
    print(datetime.now(timezone.utc))
    run(p.parse_args())
    print(datetime.now(timezone.utc),"complete")
