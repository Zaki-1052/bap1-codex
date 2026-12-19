# research/reviews/opus_audit/gst_scale/code/lib_table.py
"""Library table for the 30 GST-MeCP2 CUT&RUN libraries.

For each library: BAM, Astra's fragment HDF5 (work/retained/noncg/fragments), the lab RPKM track
(_norm.bw, bamCoverage --normalizeUsing RPKM) and the lab percentile track (_norm_rnorm.bw).
Adds BAM idxstats (mapped, unmapped, chrM, chrX) and fragment totals from the HDF5 files:
  frag_all      proper autosomal fragments (one record per pair)
  frag_q15      ... with MAPQ >= 15
  frag_q30u     ... with MAPQ >= 30 and unique endpoints (Opus 'share' denominator)
Output: results/lib_table.tsv
"""
import subprocess, sys
from pathlib import Path
import numpy as np, pandas as pd, h5py

OUT = Path(__file__).resolve().parents[1] / "results"
SAMTOOLS = "/data2/codex/work/environments/mariner_env/bin/samtools"
BAMDIR = Path("/data2/rs_256/workdir/aligned.aug10/sorted")
H5DIR = Path("/data2/codex/work/retained/noncg/fragments")
NORMDIR = Path("/media/rs_256/normalization")
AUT = [f"chr{i}" for i in range(1, 20)]

tr = pd.read_csv("/data2/codex/research/manifests/chromatin_tracks.tsv", sep="\t")
tr = tr[tr.mark == "gst"].copy()
assert len(tr) == 30, len(tr)
rows = []
for r in tr.itertuples():
    rn = Path(r.path).name
    assert rn.startswith("sorted_") and rn.endswith(".bam_norm_rnorm.bw"), rn
    bam = BAMDIR / rn.removeprefix("sorted_").removesuffix("_norm_rnorm.bw")
    norm = NORMDIR / rn.replace("_norm_rnorm.bw", "_norm.bw")
    rnorm = NORMDIR / rn
    h5 = H5DIR / f"{r.track}.h5"
    for p in (bam, norm, rnorm, h5):
        assert p.is_file(), p
    st = subprocess.run([SAMTOOLS, "idxstats", str(bam)], check=True, capture_output=True, text=True).stdout
    ix = pd.read_csv(pd.io.common.StringIO(st), sep="\t", header=None, names=["chrom", "len", "mapped", "unmapped"])
    with h5py.File(h5, "r") as h:
        assert h.attrs["path"] == str(bam), (h.attrs["path"], bam)
        fa = fq15 = fq30u = 0
        for c in AUT:
            q = h[c]["mapq"][:]; u = h[c]["unique"][:]
            fa += q.size; fq15 += int((q >= 15).sum()); fq30u += int(((q >= 30) & u).sum())
    rows.append(dict(track=r.track, stage=r.stage, genotype=r.condition, batch=str(r.batch), replicate=r.replicate,
                     role=r.role, bam=str(bam), h5=str(h5), norm_bw=str(norm), rnorm_bw=str(rnorm),
                     bam_mapped=int(ix.mapped.sum()), bam_unmapped=int(ix.unmapped.sum()),
                     bam_chrM=int(ix.loc[ix.chrom == "chrM", "mapped"].sum()),
                     bam_chrX=int(ix.loc[ix.chrom == "chrX", "mapped"].sum()),
                     bam_aut=int(ix.loc[ix.chrom.isin(AUT), "mapped"].sum()),
                     frag_all=fa, frag_q15=fq15, frag_q30u=fq30u))
    print(r.track, rows[-1]["bam_mapped"], rows[-1]["bam_unmapped"], fa, fq30u, flush=True)
D = pd.DataFrame(rows)
D.to_csv(OUT / "lib_table.tsv", sep="\t", index=False)
print("wrote", OUT / "lib_table.tsv", len(D))
