# verification/export.py
"""Package the two derived inputs needed to check the main estimates without EC2 or downloads."""
from pathlib import Path
import os
import hashlib
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
STUDY = OUT.parent/"investigations"
WORK = Path(os.environ["WORK"])/"retained"


def digest(f):
    with f.open("rb") as h:
        return hashlib.file_digest(h,"sha256").hexdigest()


def main():
    source = WORK/"acquisition/full_panel.parquet"
    assert digest(source)=="8d77e533e71392b90a7399799899c29e252ad8940392ae9cf94acafe6eb19e45"
    fields = ["chrom","start","n"]+[f"{tag}{j}" for tag in ["total","mc","hmc"] for j in range(16)]
    x = pd.read_parquet(source,columns=fields,use_threads=False)
    keys = pd.read_parquet(STUDY/"acquisition/results/windows.parquet",columns=fields[:3],use_threads=False)
    pd.testing.assert_frame_equal(keys,x[fields[:3]])
    dna = OUT/"window_dna.parquet"
    x.to_parquet(dna,index=False,compression="zstd")
    pd.testing.assert_frame_equal(x,pd.read_parquet(dna,use_threads=False))
    # Store only the derived, standardized differences used by the strand regression.
    path = WORK/"sequence/profiles.npz"
    assert digest(path)==pd.read_table(STUDY/"sequence/results/profile_hash.tsv").sha256.item()
    names = ["A","B","TM","D1"]
    with np.load(path) as a:
        p = a["profiles"][a["styles"].tolist().index("forward")][:,[a["labels"].tolist().index(k) for k in names]]
        reverse = a["complement"]
        np.testing.assert_array_equal(reverse[reverse],np.arange(4096))
        scores = p-p[reverse]
        q = pd.DataFrame(scores,columns=names)
        q.insert(0,"word",a["words"])
    file = OUT/"score_differences.tsv.gz"
    q.to_csv(file,index=False,sep="\t",compression={"method":"gzip","mtime":0},float_format="%.17g")
    np.testing.assert_allclose(pd.read_table(file)[names],scores,atol=1e-14)
    for f in [source,path,dna,file]:
        print(f,f.stat().st_size,digest(f))


if __name__=="__main__":
    main()
