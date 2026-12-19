# research/reviews/opus_audit/me3_matching/code/collect_counts.py
"""Join per-library count summaries (count_libs.py) with the manifest into results/library_counts.tsv."""
import glob
from pathlib import Path
import pandas as pd

HERE = Path(__file__).resolve().parents[1]
D = pd.concat([pd.read_csv(f, sep="\t") for f in sorted(glob.glob("/data2/codex/work/scratch/opus_audit/me3_matching/counts/*.summary.tsv"))])
M = pd.read_csv(HERE / "manifests/libraries.tsv", sep="\t", dtype=str)
D = M.drop(columns="path").merge(D, on="library")
if len(D) != len(M):
    raise SystemExit(f"{len(M) - len(D)} libraries without counts")
D.to_csv(HERE / "results/library_counts.tsv", sep="\t", index=False)
print(len(D), "libraries")
