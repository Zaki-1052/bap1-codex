# research/reviews/opus_audit/code_main/code/half_selection_bias.py
"""Is the half kept by the defective bam_fragments.py (read-1 TLEN > 0) a random half?
For each P12 H3K27ac library, split Astra's all-pair fragments into those present in the Opus file
(kept) and the rest (dropped), and compare fragment-length classes, MAPQ>=30 fraction and fwd_r1.
A length-dependent selection would bias length-sensitive shares; the corrected reruns bound the effect
on reported numbers, this script describes the mechanism."""
from datetime import datetime, timezone
import numpy as np, pandas as pd, pyarrow.parquet as pq

ASTRA = "/data2/codex/work/retained/fragments/original/"
OPUS = "/data2/codex/work/retained/opus/fragments/"


def k(df):
    return (df.ch.to_numpy(np.uint64) << np.uint64(48)) | (df.left.to_numpy(np.uint64) << np.uint64(16)) | df.span.to_numpy(np.uint64)


rows = []
for g in ["Ctrl", "Mut"]:
    for i in range(1, 5):
        n = f"H3K27acEarly{g}{i}"
        a = pq.read_table(ASTRA + n + ".parquet").to_pandas()
        o = pq.read_table(OPUS + n + ".parquet", columns=["ch", "left", "span"]).to_pandas()
        # multiset-aware: count how many copies of each key Opus kept
        ka = k(a); ko = k(o)
        uo, co = np.unique(ko, return_counts=True)
        order = np.argsort(ka, kind="stable"); ks = ka[order]
        # rank of each Astra record among identical keys
        first = np.r_[True, ks[1:] != ks[:-1]]
        grp = np.cumsum(first) - 1
        start = np.flatnonzero(first)
        rank = np.arange(ks.size) - start[grp]
        idx = np.searchsorted(uo, ks); idx = np.minimum(idx, uo.size - 1)
        kept_sorted = (uo[idx] == ks) & (rank < co[idx])
        kept = np.empty(ka.size, bool); kept[order] = kept_sorted
        span = a.span.to_numpy()
        for lab, m in [("kept", kept), ("dropped", ~kept)]:
            s = span[m]
            rows.append({"library": n, "set": lab, "n": int(m.sum()), "median_span": float(np.median(s)),
                         "frac_lt120": float((s < 120).mean()), "frac_120_250": float(((s >= 120) & (s < 250)).mean()),
                         "frac_ge250": float((s >= 250).mean()), "frac_q30": float((a.mapq.to_numpy()[m] >= 30).mean()),
                         "frac_fwd_r1": float(a.fwd_r1.to_numpy()[m].mean())})
        print(datetime.now(timezone.utc).isoformat(), n, "kept", int(kept.sum()), "of", ka.size, flush=True)
R = pd.DataFrame(rows)
R.to_csv("/data2/codex/research/reviews/opus_audit/code_main/results/half_selection_bias.tsv", sep="\t", index=False)
print(R.round(4).to_string(index=False))
