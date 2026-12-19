# research/reviews/opus_audit/genotype_sweep_chromatin/summarize.py
"""Per-group summary of verdicts from genotype_chromatin.tsv (written by analyze.py)."""
from pathlib import Path
import pandas as pd
OUT = Path(__file__).resolve().parent
d = pd.read_csv(OUT / "genotype_chromatin.tsv", sep="\t", dtype={"batch": str})
d["group"] = d["mark"] + "|" + d["stage"] + "|" + d.count_source.str.split("_").str[0]
lv = pd.read_csv(OUT / "mark_levels.tsv", sep="\t")
rows = []
for g, s in d.groupby("group"):
    r = {"group": g, "n_ctrl": (s.label == "ctrl").sum(), "n_mut": (s.label == "mut").sum(),
         "ctrl_consistent": ((s.label == "ctrl") & (s.verdict == "consistent")).sum(),
         "mut_consistent": ((s.label == "mut") & (s.verdict == "consistent")).sum(),
         "unresolved_sparse": (s.verdict == "unresolved_sparse").sum(),
         "other_verdicts": "; ".join(f"{x.library}:{x.verdict}" for x in s.itertuples()
                                     if x.verdict not in ("consistent", "unresolved_sparse", "reference_wt"))}
    rows.append(r)
df = pd.DataFrame(rows)
df.to_csv(OUT / "summary_by_group.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 140)
print(df.to_string(index=False))
