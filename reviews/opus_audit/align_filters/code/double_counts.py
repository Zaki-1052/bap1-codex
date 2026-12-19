# research/reviews/opus_audit/align_filters/code/double_counts.py
"""The P12 H2AK119ub (250823) and RING1B (260929) lab runs counted reads, not pairs: lab raw
counts are ~2x the pair counts (emulated/implied size factor = 2.000 in all 14 libraries), and
DiffBind's own summarizeOverlaps with singleEnd=TRUE at minQC 15 reproduces 93% (P12 mut4) and 92%
(RING1B mut3) of sites exactly, against 84% for pairs (logs/countmode_*.log). Approximate read-level
counting by doubling every pair count (both mates inside the site), keeping library sizes in
reads (= 2 x pairs, so size factors are unchanged), and write settings <S>x2 for deseq_emulate.R.
Usage: python double_counts.py PREFIX"""
import sys
import pandas as pd
prefix = sys.argv[1]
L = pd.read_csv(f"{prefix}_libsizes.tsv", sep="\t")
add = []
for s in ["Q0", "Q15", "Q30", "Q0D", "Q15D", "Q30D"]:
    c = pd.read_csv(f"{prefix}_counts_{s}.tsv.gz", sep="\t")
    for col in c.columns[1:]:
        c[col] = c[col] * 2
    c.to_csv(f"{prefix}_counts_{s}x2.tsv.gz", sep="\t", index=False)
    l = L[L.setting == s].copy()
    l["setting"] = f"{s}x2"
    l["libsize_reads_div2"] = l.libsize_reads_div2 * 2
    add.append(l)
pd.concat([L[~L.setting.str.endswith("x2")]] + add).to_csv(f"{prefix}_libsizes.tsv", sep="\t", index=False)
print("wrote x2 settings for", prefix)
