# research/code/core/track_identity.py
"""Test whether lab plotting references match individual BigWigs byte for byte."""
from common import *
from track_catalog import tracks
from concurrent.futures import ThreadPoolExecutor

def compare():
    q=read(OUT/"tracks_qc.tsv").groupby("track").agg({"q99":"median","mean":"mean","f_zero":"mean","sha256":"first"}).join(tracks().set_index("track"))
    no_duplicates=q.sha256.is_unique
    files=[*sorted((P/"sdsc/bigwigs").glob("*.bw")),*sorted((L/"hic/ref_bigwigs").glob("*.bw")),
           *sorted((M/"peaks/bws").glob("*.bw")),*sorted((P/"sdsc/h2az").glob("*.bw")),
           *sorted(N.glob("H2AK119ub*_*rnorm.bw"))]
    print("No duplicate source hashes",no_duplicates)
    def check(f):
        h=hash_file(f)
        ref=q.loc[q.sha256==h]
        return dict(path=str(f),size=f.stat().st_size,sha256=h,identical_track=" ".join(ref.index),
                    role=" ".join(ref.role))
    with ThreadPoolExecutor(4) as pool:
        d=pd.DataFrame(pool.map(check,files))
    write(d,OUT/"reference_identity.tsv")
    print(d[(d.role!="")&(d.role!="reference")][["path","identical_track"]].to_string(index=False))
    write(q.reset_index(),OUT/"individual_tracks.tsv")
    ev=read(R/"manifests/evoc_samples.tsv")
    files=[P/p for p in ev.mc.tolist()+ev.hmc.tolist()]
    def quantify(f):
        return dict(path=str(f),size=f.stat().st_size,sha256=hash_file(f))
    with ThreadPoolExecutor(4) as pool:
        d=pd.DataFrame(pool.map(quantify, files))
    assert d.sha256.is_unique
    write(d,OUT/"cpg_sources.tsv")

if __name__=="__main__":
    compare()
