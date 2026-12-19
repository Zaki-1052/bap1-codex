# research/reviews/opus_audit/norm_compare/verify/code/esc_p99.py
"""Lab percentile rule (p99 of 50 bp fragment-overlap coverage, bins nonzero in any library of the set) at ESC depth,
and on adult H2AK119ub thinned to 1.45 M fragments (one seed) for the 2023-09-27 and 2024-01-03 pairs."""
import numpy as np
import pandas as pd
import pyarrow.parquet as pq

BIN = 50
LIBS = pd.read_csv("/data2/codex/work/scratch/opus_audit/norm_compare_verify/libs.tsv", sep="\t", dtype=str)
z = np.load("/data2/codex/work/scratch/opus/esc_control/esc_labels_50bp.npz")
sizes = [z[f"lab_chr{i}"].size for i in range(1, 20)]
off = np.concatenate([[0], np.cumsum(sizes)])


def cov(ch, left, span):
    v = np.zeros(off[-1] + 1, dtype=np.int64)
    g0 = off[ch - 1] + left // BIN
    g1 = off[ch - 1] + np.minimum((left + span - 1) // BIN + 1, np.array(sizes)[ch - 1])
    np.add.at(v, g0, 1)
    np.add.at(v, g1, -1)
    return np.cumsum(v[:-1])


def p99_set(covs):
    union = np.zeros(off[-1], dtype=bool)
    for c in covs:
        union |= c > 0
    return [float(np.quantile(c[union].astype(float), 0.99)) for c in covs]


rows = []
sub = LIBS[(LIBS.system == "esc") & (LIBS.mark == "H2AK119ub")]
covs = []
for r in sub.itertuples():
    t = pq.read_table(f"/data2/codex/work/retained/polycomb/conway/full/aligned/{r.run}.parquet", columns=["ch", "left", "span"]).to_pandas()
    t = t[(t.ch >= 1) & (t.ch <= 19)]
    covs.append(cov(t.ch.to_numpy(np.int64), t.left.to_numpy(np.int64), t.span.to_numpy(np.int64)))
for r, p in zip(sub.itertuples(), p99_set(covs)):
    rows.append(dict(set="esc_H2AK119ub", name=r.name, p99=p))
rng = np.random.default_rng(1)
sub = LIBS[(LIBS.system == "adult") & (LIBS.mark == "H2AK119ub")]
covs, names = [], []
for r in sub.itertuples():
    t = pq.read_table(f"/data2/codex/work/retained/fragments/{r.run}.parquet", columns=["ch", "left", "span", "mapq"]).to_pandas()
    t = t[(t.mapq >= 30) & (t.ch >= 1) & (t.ch <= 19)].drop_duplicates(["ch", "left", "span"])
    t = t.iloc[rng.choice(len(t), 1_450_000, replace=False)]
    covs.append(cov(t.ch.to_numpy(np.int64), t.left.to_numpy(np.int64), t.span.to_numpy(np.int64)))
    names.append(r.name)
for n, p in zip(names, p99_set(covs)):
    rows.append(dict(set="adult_H2AK119ub_thinned_1.45M_seed1_no_lab_mask", name=n, p99=p))
out = pd.DataFrame(rows)
out.to_csv("/data2/codex/research/reviews/opus_audit/norm_compare/verify/results/p99_low_depth.tsv", sep="\t", index=False)
print(out.to_string())
