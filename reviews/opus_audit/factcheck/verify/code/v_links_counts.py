# research/reviews/opus_audit/factcheck/verify/code/v_links_counts.py
"""Own link check of the four audited documents (relative targets only; anchors not checked) and a recount of
factcheck.tsv rows by status, to compare with the auditor's key numbers."""
import re, sys
from pathlib import Path
import pandas as pd
R = Path("/data2/codex/research")
docs = [R / "OPUS_REPORT.md", R / "OPUS_HANDOFF.md", R / "investigations/ub_composition/README.md",
        R / "investigations/ub_composition/REPRODUCE.md", R / "reviews/opus_fable/README.md", R / "README.md"]
pat = re.compile(r"\]\(([^)\s]+)\)")
n = bad = ext = 0
for d in docs:
    for m in pat.finditer(d.read_text()):
        t = m.group(1)
        if t.startswith(("http://", "https://", "mailto:")):
            ext += 1; continue
        n += 1
        path = t.split("#")[0]
        if path and not (d.parent / path).exists():
            bad += 1; print("MISSING", d.relative_to(R), t)
print(f"relative links checked {n}, missing {bad}, external skipped {ext}")
f = pd.read_csv(R / "reviews/opus_audit/factcheck/factcheck.tsv", sep="\t")
print("factcheck.tsv rows", len(f)); print(f.status.value_counts().to_string())
print("severity among mismatch/partly:"); print(f[f.status.isin(["mismatch", "partly"])].severity.value_counts(dropna=False).to_string())
