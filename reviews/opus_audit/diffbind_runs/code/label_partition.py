# research/reviews/opus_audit/diffbind_runs/code/label_partition.py
# Which grouping of the eight P12 libraries did each archived P12 DiffBind run use?
# The May 2025 and August 2025 runs share identical windows and identical overall
# Conc but different group means (results/same_consensus_pairs: Fold r=0.13 for
# H3K27me3, 0.48 for H2AK119ub), so they grouped the same libraries differently.
# For every split of the 8 libraries into two groups of 4 (35 unordered splits),
# compute log2(mean normalized count, group A) - log2(mean, group B) per window and
# correlate it with each run's Fold. The split that reproduces a run's Fold is the
# grouping that run used (up to which group is called mutant).
# Usage: label_partition.py <counts.tsv: chrom start0 end sample...> <sample names csv> <out.tsv> <run label=path>...
import itertools, sys, datetime as dt
import numpy as np, pandas as pd
def log(m): print(f"[{dt.datetime.now(dt.timezone.utc):%Y-%m-%d %H:%M:%S} UTC] {m}", flush=True)
cnt = pd.read_csv(sys.argv[1], sep="\t", header=None)
names = sys.argv[2].split(",")
cnt.columns = ["chrom", "s0", "end"] + names
out = sys.argv[3]
H = ["seqnames","start","end","width","strand","Conc","Conc_g1","Conc_g2","Fold","p.value","FDR"]
X = cnt[names].to_numpy(float)
lib = X.sum(0); Xn = X / lib * lib.mean()          # scale to equal totals within the windows
rows = []
for spec in sys.argv[4:]:
    label, path = spec.split("=", 1)
    first = open(path).readline().split("\t")[0]
    r = pd.read_csv(path, sep="\t") if first == "seqnames" else pd.read_csv(path, sep="\t", header=None, names=H)
    r = r.assign(s0=r.start - 1)[["seqnames", "s0", "end", "Fold"]]
    m = cnt.merge(r, left_on=["chrom", "s0", "end"], right_on=["seqnames", "s0", "end"])
    idx = cnt.reset_index().merge(r, left_on=["chrom", "s0", "end"], right_on=["seqnames", "s0", "end"])["index"].to_numpy()
    keep = Xn[idx].mean(1) >= 10
    fold = m.Fold.to_numpy()[keep]; Y = Xn[idx][keep]
    res = []
    for A in itertools.combinations(range(len(names)), 4):
        if 0 not in A:            # unordered splits: fix library 0 in group A
            continue
        B = [i for i in range(len(names)) if i not in A]
        f = np.log2(Y[:, list(A)].mean(1) + 1) - np.log2(Y[:, B].mean(1) + 1)
        c = np.corrcoef(f, fold)[0, 1]
        res.append((abs(c), c, "+".join(names[i] for i in A), "+".join(names[i] for i in B)))
    res.sort(reverse=True)
    for rank, (ac, c, a, b) in enumerate(res[:5], 1):
        g1, g2 = (a, b) if c > 0 else (b, a)
        rows.append(dict(run=label, rank=rank, windows=int(keep.sum()), pearson_r=round(ac, 4), fold_group1=g1, fold_group2=g2))
        log(str(rows[-1]))
pd.DataFrame(rows).to_csv(out, sep="\t", index=False)
