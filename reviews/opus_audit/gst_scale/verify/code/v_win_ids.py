# research/reviews/opus_audit/gst_scale/verify/code/v_win_ids.py
"""Window BED with row IDs for v_wincov.sh: autosomal lab DiffBind windows, BED start = start - 1, 4th column =
0-based row index in MeCP2_annotated.txt. Then sorted with: sort -k1,1 -k2,2n win_all_id.bed > win_all_id.sorted.bed
(This is the same code that was first run inline at about 20:12 UTC; saved here for reproduction.)"""
import pandas as pd
S = "/data2/codex/work/scratch/opus_audit/gst_scale_verify"
p = pd.read_csv("/data2/codex/repos/mariner_hi-c/peaks/mecp2/MeCP2_annotated.txt", sep="\t", quoting=3, usecols=["seqnames", "start", "end"])
p["row"] = range(len(p)); p = p[p.seqnames.isin([f"chr{i}" for i in range(1, 20)])]
p["s0"] = p.start - 1
p[["seqnames", "s0", "end", "row"]].to_csv(f"{S}/win_all_id.bed", sep="\t", header=False, index=False)
print(len(p))
