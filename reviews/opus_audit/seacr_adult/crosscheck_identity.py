# research/reviews/opus_audit/seacr_adult/crosscheck_identity.py
"""Compare the empirical lab-file -> public-library assignment (results/class_summary.tsv) with the independent
H3K27me3 mapping from Bowtie 2 log read counts (investigations/ub_composition/other_assays/results/me3_identity.tsv),
and list identity gaps. Run: /data2/codex/work/environments/astra/bin/python -I crosscheck_identity.py > logs/crosscheck_identity.log 2>&1"""
import datetime as dt
import pandas as pd
print(f"[{dt.datetime.now(dt.timezone.utc):%Y-%m-%d %H:%M:%S} UTC] start", flush=True)
s = pd.read_csv("results/class_summary.tsv", sep="\t")
s["lab_library"] = s.peak_file.str.replace("_aligned_reads_treat.stringent.sort_subtracted.bed", "", regex=False)
m = pd.read_csv("/data2/codex/research/investigations/ub_composition/other_assays/results/me3_identity.tsv", sep="\t")
j = s[s["mark"] == "H3K27me3"].merge(m[["lab_library", "public_name"]], on="lab_library", how="left")
j["agree"] = j.assigned_public == j.public_name
print(j[["sid", "lab_library", "assigned_public", "public_name", "agree"]].to_string(index=False))
print(f"H3K27me3 agreement: {int(j.agree.sum())}/{len(j)}")
print(f"all files: verdict counts {s.verdict.value_counts().to_dict()}; date match {int(s.date_matches.sum())}/{len(s)}; "
      f"genotype match {int(s.genotype_matches.sum())}/{len(s)}")
print(f"identity SD range {s.identity_sd.min():.4f}-{s.identity_sd.max():.4f}; runner-up gap range "
      f"{s.runner_up_gap.min():.3f}-{s.runner_up_gap.max():.3f}")
for col in ("all_dup_exact", "all_dedup_exact", "lt120_dup_exact", "lt120_dedup_exact"):
    print(col, "range", s[col].min(), "-", s[col].max(), "of", s.n.iloc[0])
for col in ("all_dedup_median", "lt120_dup_median", "lt120_dedup_median"):
    print(col, "range", round(s[col].min(), 3), "-", round(s[col].max(), 3))
s[["mark", "sid", "cond", "lab_date", "lab_library", "assigned_run", "assigned_public"]].to_csv(
    "results/lab_public_map.tsv", sep="\t", index=False)
print(f"[{dt.datetime.now(dt.timezone.utc):%Y-%m-%d %H:%M:%S} UTC] done", flush=True)
