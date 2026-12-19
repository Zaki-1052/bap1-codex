# research/reviews/opus_audit/fix_rerun/verify/code/check5_figures.py
"""Check 5 (durable record): the rerun's figures and plotted tables, as committed in f3e434e, against their
.halfpair copies (pre-rerun), the .preaudit copies (made by a later writer at 21:38) and the live files.
PDFs are compared with and without lines containing /CreationDate. Also greps both figure scripts, as committed
in f3e434e, for hard-coded numeric annotations.
Usage: python check5_figures.py OUT.tsv
"""
import hashlib
import re
import subprocess
import sys
from pathlib import Path

import pandas as pd

REPO = Path("/data2/codex/research")
U = "investigations/ub_composition/"
FILES = ["figures/ub_composition_main.png", "figures/ub_composition_main.pdf", "figures/polycomb_classes.png",
         "figures/polycomb_classes.pdf", "results/figure_panelD.tsv", "results/figure_polycomb_data.tsv"]


def blob(rev, path):
    return subprocess.run(["git", "-C", str(REPO), "show", f"{rev}:{path}"], check=True, capture_output=True).stdout


def strip(b):
    return b"\n".join(l for l in b.split(b"\n") if b"CreationDate" not in l)


md5 = lambda b: hashlib.md5(b).hexdigest()
rows = []
for f in FILES:
    d, n = f.rsplit("/", 1)
    rerun = blob("f3e434e", U + f)
    half = (REPO / U / d / "superseded" / (n + ".halfpair")).read_bytes()
    pre_p = REPO / U / d / "superseded" / (n + ".preaudit")
    pre = pre_p.read_bytes() if pre_p.exists() else b""
    live = (REPO / U / f).read_bytes()
    rec = {"file": U + f, "md5_f3e434e": md5(rerun), "eq_halfpair": rerun == half, "eq_preaudit": rerun == pre,
           "eq_live": rerun == live}
    if f.endswith(".pdf"):
        rec["eq_halfpair_wo_CreationDate"] = strip(rerun) == strip(half)
    rows.append(rec)
D = pd.DataFrame(rows)
D.to_csv(sys.argv[1], sep="\t", index=False)
print(D.to_string(index=False))
for s in ["code/figure_main.py", "code/figure_polycomb.py"]:
    txt = blob("f3e434e", U + s).decode()
    print(f"\n== hard-coded numeric text in {s} (f3e434e):")
    for i, line in enumerate(txt.splitlines(), 1):
        if re.search(r"(set_title|\.text\(|label=|fig\.text)", line) and re.search(r"\d", line.split("(", 1)[-1]):
            print(f"{i}: {line.strip()[:160]}")
