# research/reviews/opus_audit/gst_scale/verify/code/v_win_withX.py
"""Window BEDs including chrX (lab DiffBind windows on chr1-19 + chrX; BED start = start - 1): all windows and UP
(FDR < 0.05, Fold > 0). Used by the second v_p99_upmask.py run. First run inline at about 20:39 UTC; saved here."""
import pandas as pd
S = "/data2/codex/work/scratch/opus_audit/gst_scale_verify"
p = pd.read_csv("/data2/codex/repos/mariner_hi-c/peaks/mecp2/MeCP2_annotated.txt", sep="\t", quoting=3, usecols=["seqnames", "start", "end", "Fold", "FDR"])
p = p[p.seqnames.isin([f"chr{i}" for i in range(1, 20)] + ["chrX"])]; p["s0"] = p.start - 1
p[["seqnames", "s0", "end"]].to_csv(f"{S}/win_all_withX.bed", sep="\t", header=False, index=False)
u = p[(p.FDR < 0.05) & (p.Fold > 0)]; u[["seqnames", "s0", "end"]].to_csv(f"{S}/win_up_withX.bed", sep="\t", header=False, index=False)
print(len(p), len(u))
