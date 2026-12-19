# research/reviews/opus_audit/settle_ctrl3/ring1b_dedup.py
"""Recount the floxed Bap1 core and flank in the RING1B BAMs as deduplicated fragments.

The lab BAMs keep PCR duplicates unflagged, so read counts arrive in clumps and binomial
intervals on reads are far too narrow (see locus_scan/). Here each properly paired read 1 gives
one fragment (leftmost position, absolute insert size), MAPQ>=30 on read 1; identical
(start, length) fragments are collapsed. Fragments are assigned by midpoint, as in
bap1_floxed_coverage.py. Same windows: core chr14:31,254,033-31,256,791; flank
31,243,400-31,253,400 and 31,257,400-31,267,400.
"""
from pathlib import Path
import pysam
import pandas as pd
from scipy.stats.contingency import odds_ratio

H = Path(__file__).resolve().parent
D = "/data2/rs_256/workdir/aligned.aug10/sorted"
CORE = (31254032, 31256791)
FL = [(31243400, 31253400), (31257400, 31267400)]
BAMS = [("p1", "ctrl", "1"), ("p1", "mut", "2"), ("p2", "ctrl", "3"), ("p2", "mut", "4"),
        ("p3", "ctrl", "5"), ("p3", "mut", "6"), ("p4", "ctrl", "9"), ("p4", "mut", "10")]
import glob
rows = []
for pair, g, idx in BAMS:
    f = glob.glob(f"{D}/sorted_26*_index_{idx}_Bap1Math1_adult_{g}_RING1B_*_aligned_reads.bam")
    assert len(f) == 1, f
    frags, frags_dup = set(), 0
    with pysam.AlignmentFile(f[0]) as bam:
        for r in bam.fetch("chr14", 31243400 - 1000, 31267400 + 1000):
            if not r.is_read1 or not r.is_proper_pair or r.is_secondary or r.is_supplementary:
                continue
            if r.mapping_quality < 30:
                continue
            tl = abs(r.template_length)
            left = min(r.reference_start, r.next_reference_start)
            frags_dup += 1
            frags.add((left, tl))
    core = flank = 0
    for left, tl in frags:
        mid = left + tl // 2
        if CORE[0] <= mid < CORE[1]:
            core += 1
        elif any(s <= mid < e for s, e in FL):
            flank += 1
    rows.append({"pair": pair, "genotype": g, "index": idx, "core": core, "flank": flank,
                 "read1_records": frags_dup, "unique_fragments": len(frags), "bam": Path(f[0]).name})
df = pd.DataFrame(rows)
out = []
for p, gdf in df.groupby("pair"):
    c = gdf[gdf.genotype == "ctrl"].iloc[0]; m = gdf[gdf.genotype == "mut"].iloc[0]
    r = odds_ratio([[m.core, m.flank], [c.core, c.flank]])
    lo, hi = r.confidence_interval()
    out.append({"pair": p, "ctrl_core": c.core, "ctrl_flank": c.flank, "mut_core": m.core, "mut_flank": m.flank,
                "odds_ratio": round(r.statistic, 3), "lo": round(lo, 3), "hi": round(hi, 3)})
ctl = df[df.genotype == "ctrl"]; mu = df[df.genotype == "mut"]
r = odds_ratio([[mu.core.sum(), mu.flank.sum()], [ctl.core.sum(), ctl.flank.sum()]])
out.append({"pair": "all", "ctrl_core": ctl.core.sum(), "ctrl_flank": ctl.flank.sum(), "mut_core": mu.core.sum(),
            "mut_flank": mu.flank.sum(), "odds_ratio": round(r.statistic, 3),
            "lo": round(r.confidence_interval()[0], 3), "hi": round(r.confidence_interval()[1], 3)})
df.to_csv(H / "ring1b_dedup_counts.tsv", sep="\t", index=False)
pd.DataFrame(out).to_csv(H / "ring1b_dedup_pair_odds.tsv", sep="\t", index=False)
print(df.to_string(index=False)); print(pd.DataFrame(out).to_string(index=False))
