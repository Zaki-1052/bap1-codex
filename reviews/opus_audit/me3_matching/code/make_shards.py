# research/reviews/opus_audit/me3_matching/code/make_shards.py
"""Split manifests/libraries.tsv into 4 shards for parallel count_libs.py runs (adult H3K27me3 first)."""
from pathlib import Path
import pandas as pd

HERE = Path(__file__).resolve().parents[1]
M = pd.read_csv(HERE / "manifests/libraries.tsv", sep="\t", dtype=str)
me3 = M[(M.assay == "H3K27me3") & (M.stage == "adult")]
rest = M.drop(me3.index)
for i, s in enumerate([me3.iloc[::2], me3.iloc[1::2], rest.iloc[::2], rest.iloc[1::2]]):
    s.to_csv(HERE / f"manifests/shard{i}.tsv", sep="\t", index=False)
    print(i, len(s))
