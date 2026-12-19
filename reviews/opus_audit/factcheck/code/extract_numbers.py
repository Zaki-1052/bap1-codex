# research/reviews/opus_audit/factcheck/code/extract_numbers.py
"""Emit one row per numeric token per line of the audited Markdown files (skeleton for factcheck.tsv).

Usage: python -B extract_numbers.py <frozen_dir> <out_tsv>
Reads the frozen copies made at the start of the audit, so line numbers refer to those versions.
"""
import re, sys, pathlib
frozen, out = pathlib.Path(sys.argv[1]), sys.argv[2]
files = {"OPUS_REPORT.md": "R", "OPUS_HANDOFF.md": "H", "ubc_README.md": "U", "ubc_REPRODUCE.md": "P"}
num = re.compile(r"[−+\-]?\d[\d,]*(?:\.\d+)?%?")
rows = []
for f, tag in files.items():
    for i, line in enumerate((frozen / f).read_text().splitlines(), 1):
        # drop link targets so path digits are not counted
        text = re.sub(r"\]\([^)]*\)", "]", line)
        text = re.sub(r"`[^`]*`", "", text)
        for m in num.finditer(text):
            rows.append((tag, i, m.group(0), text.strip()[:160].replace("\t", " ")))
with open(out, "w") as fh:
    fh.write("doc\tline\ttoken\tcontext\n")
    for r in rows:
        fh.write("\t".join(map(str, r)) + "\n")
print(len(rows), "numeric tokens;", {t: sum(1 for r in rows if r[0] == t) for t in files.values()})
