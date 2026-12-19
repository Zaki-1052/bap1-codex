# research/reviews/opus_audit/genotype_sweep_chromatin/dup_check.py
"""Library-wide duplicate check: raw vs position-collapsed read-1 fragments (MAPQ>=30, proper
pairs) over chr14:30-35 Mb, to test whether the high duplicate fraction seen in the Bap1
windows of RING1B libraries is a property of the whole library (PCR duplicates) rather than of
the locus. Compared with GST-MeCP2 and H2A.Z libraries of similar depth."""
import sys, time
from pathlib import Path
import pandas as pd, pysam
OUT = Path(__file__).resolve().parent
lib = pd.read_csv(OUT / "libraries.tsv", sep="\t")
lib = lib[(lib.source == "bam") & (lib.mark.isin(["RING1B", "GST-MeCP2", "H2AZub"])) ]
rows = []
for r in lib.itertuples():
    if r.mark != "RING1B" and not (r.stage == "adult"):
        continue
    bam = pysam.AlignmentFile(r.path)
    n, seen = 0, set()
    for a in bam.fetch("chr14", 30_000_000, 35_000_000):
        if a.flag & 3844 or a.mapping_quality < 30 or not a.is_read1 or not a.is_proper_pair:
            continue
        tl = abs(a.template_length)
        if tl == 0 or tl > 2000:
            continue
        n += 1
        seen.add((min(a.reference_start, a.next_reference_start), tl))
    rows.append({"library": r.library, "mark": r.mark, "raw": n, "collapsed": len(seen), "dup_frac": 1 - len(seen) / n})
df = pd.DataFrame(rows)
df.to_csv(OUT / "dup_check.tsv", sep="\t", index=False, float_format="%.4g")
print(time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime()))
print(df.groupby("mark").dup_frac.describe().round(3).to_string())
print(df[df.mark == "RING1B"].to_string(index=False))
