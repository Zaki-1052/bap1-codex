# research/reviews/opus_audit/genotype_sweep_chromatin/identity_check.py
"""Side check on antibody identity in the H2A.Z family (prompted by Bap1-locus profiles: the
promoter share of H2AZac_early_mut3 resembles H2A.Zub libraries and that of H2AZub_early_mut2
resembles H2A.Zac). Genome-wide proxy: fraction of read-1 fragments (MAPQ>=30) on chr19 whose
midpoint lies within +-1 kb of any annotated GENCODE vM25 gene start, for every H2A.Z-family
BAM (early and adult). Not a genotype test; reported as a note."""
import gzip, time
from pathlib import Path
import numpy as np, pandas as pd, pysam
OUT = Path(__file__).resolve().parent
GTF = "/data2/codex/repos/mariner_hi-c/abc/reference/gencode.vM25.annotation.gtf.gz"
tss = []
with gzip.open(GTF, "rt") as fh:
    for l in fh:
        if l.startswith("chr19\t"):
            f = l.split("\t")
            if f[2] == "gene":
                tss.append(int(f[3]) - 1 if f[6] == "+" else int(f[4]) - 1)
tss = np.unique(np.array(tss))
mask = np.zeros(61_500_000, dtype=bool)
for t in tss:
    mask[max(0, t - 1000): t + 1000] = True
lib = pd.read_csv(OUT / "libraries.tsv", sep="\t")
lib = lib[(lib.source == "bam") & lib.mark.str.startswith("H2AZ")]
rows = []
for r in lib.itertuples():
    bam = pysam.AlignmentFile(r.path)
    mids = []
    for a in bam.fetch("chr19"):
        if a.flag & 3844 or a.mapping_quality < 30 or not a.is_read1 or not a.is_proper_pair:
            continue
        tl = abs(a.template_length)
        if 0 < tl <= 2000:
            mids.append(min(a.reference_start, a.next_reference_start) + tl // 2)
    mids = np.array(mids)
    rows.append({"library": r.library, "mark": r.mark, "stage": r.stage, "n": len(mids),
                 "tss_frac": mask[mids].mean(), "median_tlen_proxy": np.nan})
df = pd.DataFrame(rows)
df.to_csv(OUT / "identity_check.tsv", sep="\t", index=False, float_format="%.4g")
print(time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime()), "TSS fraction of chr19 territory", round(mask[:61_431_566].mean(), 4))
print(df.sort_values(["stage", "mark", "library"]).to_string(index=False))
