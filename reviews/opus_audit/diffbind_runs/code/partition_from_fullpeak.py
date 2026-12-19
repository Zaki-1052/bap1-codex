# research/reviews/opus_audit/diffbind_runs/code/partition_from_fullpeak.py
# Which grouping of the eight P12 libraries did each archived 401 bp P12 run use?
# The May 2025 and August 2025 runs share identical windows and identical overall
# Conc but different group means (logs/same_consensus_pairs.log), i.e. the same
# libraries grouped differently. Per-sample normalized counts exist for the
# full-peak runs of the same libraries (250823 for H2AK119ub, lab BAMs; 261031
# for H3K27me3, public-SRA realignments of the same libraries). Each 401 bp window
# is assigned the counts of the full-peak region that contains its centre. For all
# 35 splits of the 8 libraries into two groups of 4, the split's log2 fold
# (group A mean over group B mean) is correlated with each run's window Fold.
# The best split is the grouping the run used (up to which side is "mut").
# Usage: partition_from_fullpeak.py <normalized_counts.csv> <out.tsv> <label=run_table>...
import itertools, sys, datetime as dt
import numpy as np, pandas as pd
def log(m): print(f"[{dt.datetime.now(dt.timezone.utc):%Y-%m-%d %H:%M:%S} UTC] {m}", flush=True)
nc = pd.read_csv(sys.argv[1], index_col=0)
samples = [c for c in nc.columns if c.startswith(("ctrl", "mut"))]
H = ["seqnames","start","end","width","strand","Conc","Conc_g1","Conc_g2","Fold","p.value","FDR"]
rows = []
for spec in sys.argv[3:]:
    label, path = spec.split("=", 1)
    f = open(path).readline().split("\t")[0]
    r = pd.read_csv(path, sep="\t") if f == "seqnames" else pd.read_csv(path, sep="\t", header=None, names=H)
    r["mid"] = (r.start + r.end) // 2
    vals, folds = [], []
    for chrom, g in r.groupby("seqnames"):
        reg = nc[nc.seqnames == chrom].sort_values("start")
        if reg.empty: continue
        st, en = reg.start.to_numpy(), reg.end.to_numpy()
        i = np.searchsorted(st, g.mid.to_numpy(), side="right") - 1
        ok = (i >= 0) & (g.mid.to_numpy() <= en[np.clip(i, 0, None)])
        vals.append(reg[samples].to_numpy()[i[ok]]); folds.append(g.Fold.to_numpy()[ok])
    X = np.vstack(vals); fold = np.concatenate(folds)
    keep = X.mean(1) >= 10; X, fold = X[keep], fold[keep]
    res = []
    for A in itertools.combinations(range(8), 4):
        if 0 not in A: continue
        B = [i for i in range(8) if i not in A]
        fa = np.log2(X[:, list(A)].mean(1) + 1) - np.log2(X[:, B].mean(1) + 1)
        c = np.corrcoef(fa, fold)[0, 1]
        res.append((abs(c), c, [samples[i] for i in A], [samples[i] for i in B]))
    res.sort(key=lambda t: -t[0])
    true_c = [t for t in res if set(t[2]) in ({"ctrl1","ctrl2","ctrl3","ctrl4"}, {"mut1","mut2","mut3","mut4"})][0]
    for rank, (ac, c, a, b) in enumerate(res[:3], 1):
        mut_side, ctrl_side = (a, b) if c > 0 else (b, a)
        rows.append(dict(run=label, rank=rank, windows=int(keep.sum()), abs_r=round(ac, 4),
                         grouped_as_mut="+".join(mut_side), grouped_as_ctrl="+".join(ctrl_side),
                         r_of_genotype_split=round(true_c[1] if set(true_c[2]) == {"mut1","mut2","mut3","mut4"} else -true_c[1], 4)))
        log(str(rows[-1]))
pd.DataFrame(rows).to_csv(sys.argv[2], sep="\t", index=False)
