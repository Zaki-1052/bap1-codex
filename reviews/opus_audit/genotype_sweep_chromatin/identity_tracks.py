# research/reviews/opus_audit/genotype_sweep_chromatin/identity_tracks.py
"""Is the early H2A.Zac mut3 / H2A.Zub mut2 profile swap also present in (a) the first-generation
BAM copies (H2AZ_{ctrl,mut}_early_sorted/) and (b) the lab's early genotype bigwigs
(/data2/rs_256/genomewide_plots/H2Az_early_genotype_bws/), which Astra used?
Metric: fraction of chr19 signal within +-1 kb of GENCODE vM25 gene starts (as identity_check.py)."""
import glob, gzip, time
from pathlib import Path
import numpy as np, pandas as pd, pysam, pyBigWig
OUT = Path(__file__).resolve().parent
GTF = "/data2/codex/repos/mariner_hi-c/abc/reference/gencode.vM25.annotation.gtf.gz"
L = 61_431_566
tss = []
with gzip.open(GTF, "rt") as fh:
    for l in fh:
        if l.startswith("chr19\t"):
            f = l.split("\t")
            if f[2] == "gene":
                tss.append(int(f[3]) - 1 if f[6] == "+" else int(f[4]) - 1)
mask = np.zeros(L, dtype=bool)
for t in tss:
    mask[max(0, t - 1000): t + 1000] = True
rows = []
for p in sorted(glob.glob("/data2/rs_256/genomewide_plots/H2Az_early_genotype_bws/*/*.bw")):
    bw = pyBigWig.open(p)
    v = np.nan_to_num(np.array(bw.values("chr19", 0, L), dtype=float))
    rows.append({"source": "lab_early_genotype_bigwig", "file": Path(p).name, "tss_frac": v[mask].sum() / v.sum()})
for p in sorted(glob.glob("/data/rs_256/workdir/aligned.aug10/H2AZ_*_early_sorted/sorted_H2AZ*_early_aligned_reads.bam")):
    mids = []
    for a in pysam.AlignmentFile(p).fetch("chr19"):
        if a.flag & 3844 or a.mapping_quality < 30 or not a.is_read1 or not a.is_proper_pair:
            continue
        tl = abs(a.template_length)
        if 0 < tl <= 2000:
            mids.append(min(a.reference_start, a.next_reference_start) + tl // 2)
    mids = np.array(mids)
    rows.append({"source": "first_generation_bam", "file": Path(p).name, "tss_frac": mask[mids].mean()})
df = pd.DataFrame(rows)
df.to_csv(OUT / "identity_tracks.tsv", sep="\t", index=False, float_format="%.4f")
print(time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime()))
pd.set_option("display.width", 200); pd.set_option("display.max_rows", 200)
print(df.to_string(index=False))
