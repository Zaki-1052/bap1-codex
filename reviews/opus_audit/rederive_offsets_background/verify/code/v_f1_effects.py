# research/reviews/opus_audit/rederive_offsets_background/verify/code/v_f1_effects.py
"""Verifier check of the claimed effect of F1: P12 H2AK119ub class-share genotype effects (mean over the
4 same-number pairs of log2 mutant/control share) on the half-pair parquets (work/retained/opus/fragments)
versus the full-pair parquets (work/scratch/opus/other_assays/fragments). MAPQ>=30, (ch,left,span) dedup,
midpoint assignment, labels_50bp.npz, readable denominator. Also reports full/half row and unique-count ratios."""
import time
import numpy as np, pandas as pd, pyarrow.parquet as pq
BIN = 50
z = np.load("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz")
NAMES = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only"]
SRC = {"half": "/data2/codex/work/retained/opus/fragments", "full": "/data2/codex/work/scratch/opus/other_assays/fragments"}
print("start", time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), flush=True)
def shares(path):
    t = pq.read_table(path, columns=["ch", "left", "span", "mapq"]).to_pandas()
    n_raw = len(t)
    t = t[(t.mapq >= 30) & (t.ch >= 1) & (t.ch <= 19)].drop_duplicates(["ch", "left", "span"])
    mid = (t.left.to_numpy(np.int64) + t.span.to_numpy(np.int64) // 2) // BIN; chs = t.ch.to_numpy()
    cnt = np.zeros(8, np.int64)
    for c in range(1, 20):
        lab = z[f"lab_chr{c}"]; m = mid[chs == c]; m = m[m < lab.size]
        cnt += np.bincount(lab[m], minlength=8)
    return n_raw, len(t), cnt[:7] / cnt[:7].sum()
rows = []; S = {}
for src, d in SRC.items():
    for g in ("Ctrl", "Mut"):
        for i in range(1, 5):
            n_raw, n_u, s = shares(f"{d}/H2AK119ubEarly{g}{i}.parquet")
            S[(src, g, i)] = s
            rows.append({"source": src, "library": f"H2AK119ubEarly{g}{i}", "n_raw": n_raw, "n_q30u": n_u})
            print(src, g, i, n_raw, n_u, time.strftime("%H:%M:%S", time.gmtime()), flush=True)
C = pd.DataFrame(rows).pivot(index="library", columns="source", values=["n_raw", "n_q30u"])
C["raw_half_over_full"] = C[("n_raw", "half")] / C[("n_raw", "full")]
C["q30u_half_over_full"] = C[("n_q30u", "half")] / C[("n_q30u", "full")]
print(C.to_string())
E = []
for src in SRC:
    for i in range(1, 5):
        e = np.log2(S[(src, "Mut", i)] / S[(src, "Ctrl", i)])
        E.append({"source": src, "pair": i, **dict(zip(NAMES, e))})
E = pd.DataFrame(E)
E.to_csv("results/f1_p12ub_pair_effects.tsv", sep="\t", index=False)
m = E.groupby("source")[NAMES].mean()
print("mean pair effects (log2 mut/ctrl share):"); print(m.round(4).to_string())
diff = (E[E.source == "half"].set_index("pair")[NAMES] - E[E.source == "full"].set_index("pair")[NAMES])
print("max |half-full| mean effect:", round(float((m.loc["half"] - m.loc["full"]).abs().max()), 4),
      " max |half-full| per pair:", round(float(diff.abs().to_numpy().max()), 4))
print("end", time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
