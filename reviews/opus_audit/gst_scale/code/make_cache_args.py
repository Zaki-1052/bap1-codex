# research/reviews/opus_audit/gst_scale/code/make_cache_args.py
"""Write the 4 argument lists for track_cache.py workers (name=bigwig pairs: each library's __rnorm and __norm
tracks plus the pooled MeCP2Ctrl/Mut.bw). Output: work/scratch/opus_audit/gst_scale/tmp/cache_args_<k>.txt
Then: python code/track_cache.py <scratch>/bins $(cat tmp/cache_args_<k>.txt) for k = 0..3."""
from pathlib import Path
import pandas as pd
D = Path(__file__).resolve().parents[1]
T = Path("/data2/codex/work/scratch/opus_audit/gst_scale/tmp"); T.mkdir(parents=True, exist_ok=True)
d = pd.read_csv(D / "results/lib_table.tsv", sep="\t")
args = []
for r in d.itertuples():
    args += [f"{r.track}__rnorm={r.rnorm_bw}", f"{r.track}__norm={r.norm_bw}"]
args += ["pooled_MeCP2Ctrl=/media/rs_256/normalization/MeCP2Ctrl.bw", "pooled_MeCP2Mut=/media/rs_256/normalization/MeCP2Mut.bw"]
for k in range(4):
    (T / f"cache_args_{k}.txt").write_text("\n".join(args[k::4]) + "\n")
print(len(args), "tracks in 4 lists")
