# research/reviews/opus_audit/genotype_sweep_chromatin/loxp_probe.py
"""Feasibility probe: for every BAM in libraries.tsv plus the first-generation H2A.Z copies,
count reads in chr14:31,250,000-31,260,000 (including unmapped mates placed at their partner's
position) and reads containing a loxP 13-bp arm (ATAACTTCGTATA / TATACGAAGTTAT, either strand)."""
import glob, time
from pathlib import Path
import pandas as pd, pysam
OUT = Path(__file__).resolve().parent
ARMS = ["ATAACTTCGTATA", "TATACGAAGTTAT"]
lib = pd.read_csv(OUT / "libraries.tsv", sep="\t")
paths = list(lib[lib.source == "bam"][["library", "path"]].itertuples(index=False, name=None))
for p in sorted(glob.glob("/data/rs_256/workdir/aligned.aug10/H2AZ_*_late_sorted/sorted_H2AZ*_late_aligned_reads.bam")
                + glob.glob("/data/rs_256/workdir/aligned.aug10/H2AZ_ctrl_early_sorted/sorted_H2AZ*_early_aligned_reads.bam")
                + glob.glob("/data/rs_256/workdir/aligned.aug10/H2AZ_mut_early_sorted/sorted_H2AZ*_early_aligned_reads.bam")):
    paths.append(("gen1:" + Path(p).name.replace("sorted_", "").replace("_aligned_reads.bam", ""), p))
rows = []
for name, p in paths:
    try:
        bam = pysam.AlignmentFile(p)
        bam.check_index()
    except Exception as e:
        rows.append({"library": name, "path": p, "error": str(e)[:80]})
        continue
    n = unm = lox = lox_unm = 0
    for a in bam.fetch("chr14", 31250000, 31260000):
        if a.is_secondary or a.is_supplementary:
            continue
        n += 1
        s = a.query_sequence or ""
        hit = any(x in s for x in ARMS)
        unm += a.is_unmapped
        lox += hit
        lox_unm += hit and a.is_unmapped
    rows.append({"library": name, "path": p, "reads": n, "unmapped_placed": unm, "loxp_arm_reads": lox, "loxp_arm_unmapped": lox_unm})
df = pd.DataFrame(rows)
df.to_csv(OUT / "loxp_probe.tsv", sep="\t", index=False)
print(time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime()))
pd.set_option("display.width", 200); pd.set_option("display.max_rows", 300)
print(df.drop(columns=["path"]).to_string(index=False))
