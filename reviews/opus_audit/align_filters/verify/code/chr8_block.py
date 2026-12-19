# research/reviews/opus_audit/align_filters/verify/code/chr8_block.py
# AF-7 independent recount (verifier). Per adult H2AK119ub public library (realigned parquet; autosomes,
# pair-minimum MAPQ, duplicates kept): fragments in chr8:30,000,000-43,000,000 (fragment start inside),
# split by MAPQ<30 / >=30, as a share of all autosomal fragments. Then per collection date:
# log2(mean mutant share / mean control share), raw counts printed so tiny denominators are visible.
# Also per-library low-MAPQ fraction inside the block vs genome-wide (haplotype test: a Cre-positive,
# Bap1-intact control (Ctrl3) carrying the same haplotype would look mutant-like here).
import sys, datetime
import numpy as np, pandas as pd, pyarrow.parquet as pq, pyarrow.compute as pc

def stamp(*a):
    print(datetime.datetime.now(datetime.timezone.utc).strftime("[%Y-%m-%d %H:%M:%S UTC]"), *a, flush=True)

lib = pd.read_csv(sys.argv[1], sep="\t")
lib = lib[lib["mark"] == "H2AK119ubLate"].copy()
rows = []
for _, r in lib.iterrows():
    t = pq.read_table(r["parquet"], columns=["ch", "left", "mapq"])
    ch = t["ch"].to_numpy(); left = t["left"].to_numpy(); mq = t["mapq"].to_numpy()
    tot = len(ch); low = mq < 30
    blk = (ch == 8) & (left >= 30_000_000) & (left < 43_000_000)
    rows.append(dict(lib=r["lib"], genotype=r["genotype"], date=r["pair"], total=tot, total_low=int(low.sum()),
                     block_all=int(blk.sum()), block_low=int((blk & low).sum()), block_high=int((blk & ~low).sum())))
    stamp(r["lib"], rows[-1])
d = pd.DataFrame(rows)
d["share_block_low"] = d.block_low / d.total
d["share_block_high"] = d.block_high / d.total
d["lowfrac_block"] = d.block_low / d.block_all
d["lowfrac_genome"] = d.total_low / d.total
d.to_csv(sys.argv[2] + "_per_library.tsv", sep="\t", index=False)
out = []
for date, g in d.groupby("date"):
    m = g[g.genotype == "mut"]; c = g[g.genotype == "ctrl"]
    out.append(dict(date=date, mut=",".join(m.lib), ctrl=",".join(c.lib),
                    log2_low=np.log2(m.share_block_low.mean() / c.share_block_low.mean()),
                    log2_high=np.log2(m.share_block_high.mean() / c.share_block_high.mean()),
                    log2_low_within_lowmapq=np.log2((m.block_low / m.total_low).mean() / (c.block_low / c.total_low).mean()),
                    mut_block_low=int(m.block_low.sum()), ctrl_block_low=int(c.block_low.sum())))
o = pd.DataFrame(out); o.to_csv(sys.argv[2] + "_by_date.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(d.to_string(index=False)); print(o.to_string(index=False))
print("mean log2_low over dates", o.log2_low.mean())
stamp("done")
