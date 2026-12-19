# /data2/codex/research/reviews/opus_audit/provenance/verify/code/v6_quiet_share_by_library.py
# Per-library quiet/readable and domain/readable shares for the 8 adult H3K27me3 libraries (Opus's
# me3_selection_counts.tsv), to see which library of the 2024-07-25 pair drives that pair's extreme contrast.
# The pair-level quiet column is a mutant/control log ratio and cannot by itself assign the deviation to one library.
# (Run at 20:14:54 UTC as an identical inline heredoc; saved here verbatim for rerun.) Read-only.
import datetime, numpy as np, pandas as pd
print("UTC", datetime.datetime.now(datetime.timezone.utc).isoformat())
D = pd.read_csv("/data2/codex/research/investigations/ub_composition/results/me3_selection_counts.tsv", sep="\t")
D["quiet_share"] = D.quiet / D.readable; D["ctrl_adult_share"] = D.ctrl_adult / D.readable
for g, s in D.groupby("genotype"):
    s = s.copy(); s["log2_quiet_vs_genotype_mean"] = np.log2(s.quiet_share / s.quiet_share.mean())
    s["log2_domain_vs_genotype_mean"] = np.log2(s.ctrl_adult_share / s.ctrl_adult_share.mean())
    print(s[["name", "date", "readable", "quiet_share", "ctrl_adult_share", "log2_quiet_vs_genotype_mean", "log2_domain_vs_genotype_mean"]].round(4).to_string(index=False))
