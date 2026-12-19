# research/reviews/opus_audit/rederive_offsets_background/code/lab_binset_totals.py
"""Variant totals for part (a), to explain small differences from the reported offsets.
Bin sets: (1) chr1-19, all bins; (2) chr1-19 + chrX, all bins; (3) chr1-19 + chrX minus
50 bp bins touched by the lab manual mask (manual.mask.ultimate.bed), i.e. the bin set of
the lab percentile script (zero bins add nothing to a sum). Sums use pyBigWig exact
per-base sums / 50 (= sum of 50 bp bin values). Check: variant (1) must equal
track_totals.py total_all."""
import sys, time
import numpy as np, pandas as pd, pyBigWig
ROOT = "/data/rs_256/genomewide_plots"
MASK = "/data2/codex/repos/mariner_hi-c/lab/pipeline-scripts/media_normalization/manual.mask.ultimate.bed"
AUTO = [f"chr{i}" for i in range(1, 20)]
def log(m): print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), m, flush=True)
mask = pd.read_csv(MASK, sep="\t", header=None, usecols=[0, 1, 2], names=["c", "s", "e"])
mask["s"] = (mask.s // 50) * 50; mask["e"] = -(-mask.e // 50) * 50
merged = []
for c, g in mask.sort_values(["c", "s"]).groupby("c"):
    cs, ce = None, None
    for s, e in zip(g.s, g.e):
        if cs is None: cs, ce = s, e
        elif s <= ce: ce = max(ce, e)
        else: merged.append((c, cs, ce)); cs, ce = s, e
    merged.append((c, cs, ce))
log(f"mask: {len(mask)} intervals, {len(merged)} merged bin-snapped, {sum(e-s for _, s, e in merged)} bp")
rows = []
names = [("ub", c, i, f"H2AK119ub{c.capitalize()}{i}.bw") for c in ("ctrl", "mut") for i in range(1, 7)]
names += [("ac", c, i, f"H3K27ac{c.capitalize()}{i}.bw") for c in ("ctrl", "mut") for i in range(1, 6)]
names += [("me3", c, i, f"H3K27me3{c}{i}.bw") for c in ("ctrl", "mut") for i in range(1, 5)]
for mark, cond, rep, fn in names:
    bw = pyBigWig.open(f"{ROOT}/{fn}"); ch = bw.chroms()
    def csum(c, s=0, e=None):
        e = ch[c] if e is None else min(e, ch[c])
        if s >= e: return 0.0
        v = bw.stats(c, s, e, type="sum", exact=True)[0]
        return 0.0 if v is None else v / 50.0
    auto = sum(csum(c) for c in AUTO)
    x = csum("chrX") if "chrX" in ch else np.nan
    m = sum(csum(c, s, e) for c, s, e in merged if c in AUTO + ["chrX"] and c in ch)
    rows.append(dict(mark=mark, cond=cond, rep=rep, auto_all=auto, autoX_all=auto + x, autoX_minus_mask=auto + x - m, mask_sum=m))
    bw.close()
df = pd.DataFrame(rows)
df.to_csv(sys.argv[1], sep="\t", index=False)
log("\n" + df.to_string())
