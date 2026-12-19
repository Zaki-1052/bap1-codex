# research/reviews/opus_audit/snp_blocks/verify/code/pileup_count.py
"""Parse `samtools mpileup` text (no reference given, one BAM) from stdin into per-position A/C/G/T counts.
Handles ^Q read starts, $ ends, +N/-N indel sequences, * deletions and >/< reference skips.
Usage: samtools mpileup ... | python pileup_count.py <out.tsv.gz>
"""
import sys, gzip, re

IND = re.compile(r"[+-](\d+)")

def count(s):
    a = c = g = t = 0
    i, n = 0, len(s)
    while i < n:
        ch = s[i]
        if ch == "^":
            i += 2; continue
        if ch == "+" or ch == "-":
            m = IND.match(s, i)
            i = m.end() + int(m.group(1)); continue
        u = ch.upper()
        if u == "A": a += 1
        elif u == "C": c += 1
        elif u == "G": g += 1
        elif u == "T": t += 1
        i += 1
    return a, c, g, t

out = gzip.open(sys.argv[1], "wt")
out.write("chrom\tpos1\tA\tC\tG\tT\n")
nl = 0
for line in sys.stdin:
    f = line.rstrip("\n").split("\t")
    if len(f) < 5 or f[3] == "0":
        continue
    a, c, g, t = count(f[4])
    if a + c + g + t:
        out.write(f"{f[0]}\t{f[1]}\t{a}\t{c}\t{g}\t{t}\n")
    nl += 1
out.close()
print("positions parsed", nl, file=sys.stderr)
