# research/reviews/opus_audit/code_delegates_2/code/fragment_copies.py
"""Compare Opus's own lab-BAM fragment parquets (work/retained/opus/fragments/) with the copies other_assays read
(P12 H2AK119ub: work/scratch/opus/other_assays/fragments/; RING1B and P12 H3K27me3: work/retained/polycomb/bam_fragments/).
For each pair: row count, MAPQ>=30 count, unique MAPQ>=30 (chrom,left,span) count, and whether the sorted unique
MAPQ>=30 fragment sets are identical."""
from pathlib import Path
import numpy as np, pandas as pd, pyarrow.parquet as pq
O = Path("/data2/codex/work/retained/opus/fragments")
pairs = [(f"H2AK119ubEarly{g}{i}", f"/data2/codex/work/scratch/opus/other_assays/fragments/H2AK119ubEarly{g}{i}.parquet")
         for g in ["Ctrl", "Mut"] for i in range(1, 5)]
pairs += [(f"H3K27me3Early{g}{i}", f"/data2/codex/work/retained/polycomb/bam_fragments/H3K27me3Early{g}{i}.parquet")
          for g in ["Ctrl", "Mut"] for i in range(1, 5)]
ring = {"RING1B_260810_1_ctrl": "Ring1Bctrl1", "RING1B_260810_3_ctrl": "Ring1Bctrl2", "RING1B_260810_5_ctrl": "Ring1Bctrl3",
        "RING1B_260430_9_ctrl": "Ring1Bctrl4", "RING1B_260810_2_mut": "Ring1Bmut1", "RING1B_260810_4_mut": "Ring1Bmut2",
        "RING1B_260810_6_mut": "Ring1Bmut3", "RING1B_260430_10_mut": "Ring1Bmut4"}
pairs += [(k, f"/data2/codex/work/retained/polycomb/bam_fragments/{v}.parquet") for k, v in ring.items()]
def uniq(p):
    t = pq.read_table(p).to_pandas()
    cols = list(t.columns)
    q = t[t.mapq >= 30]
    key = np.unique(q.ch.astype(np.int64).to_numpy() << 48 | q.left.astype(np.int64).to_numpy() << 16 | q.span.astype(np.int64).to_numpy())
    return len(t), len(q), key, cols
rows = []
for name, other in pairs:
    a = O / f"{name}.parquet"
    if not a.exists():
        rows.append(dict(opus=name, other=other, note="opus copy absent")); continue
    na, qa, ka, ca = uniq(a); nb, qb, kb, cb = uniq(other)
    rows.append(dict(opus=name, other=Path(other).name, rows_opus=na, rows_other=nb, q30_opus=qa, q30_other=qb,
                     unique_opus=len(ka), unique_other=len(kb), identical_unique_sets=bool(len(ka) == len(kb) and np.array_equal(ka, kb)),
                     cols_opus=",".join(ca)))
    print(rows[-1], flush=True)
D = pd.DataFrame(rows)
D.to_csv("/data2/codex/research/reviews/opus_audit/code_delegates_2/results/fragment_copies.tsv", sep="\t", index=False)
print(D.drop(columns=["cols_opus"], errors="ignore").to_string(index=False))
