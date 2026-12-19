# research/reviews/opus_audit/upstream/code/o3_anchor.py
"""Anchor the Cre rerun of O3: compare the 'with_cre' rows of results/compartment_cre_ub_ring1b_*.tsv
with Opus's archived investigations/ub_composition/compartment/{summary.tsv,matched_contrasts.tsv}.
Output: results/o3_anchor.tsv
"""
from pathlib import Path

import pandas as pd

OUT = Path(__file__).resolve().parents[1] / "results"
ARC = Path("/data2/codex/research/investigations/ub_composition/compartment")


def main():
    mine = pd.read_csv(OUT / "compartment_cre_ub_ring1b_summary.tsv", sep="\t")
    mine = mine[mine.version == "with_cre"]
    arc = pd.read_csv(ARC / "summary.tsv", sep="\t")
    rows = []
    for t, key in [("quiet_by_PC1q", "pcq"), ("quiet_by_dist", "dist")]:
        a = arc[(arc.table == t) & arc.mark.isin(["ub", "ring1b"]) & (arc.age == "adult")]
        b = mine[mine.table == t]
        j = a.merge(b, on=["mark", key], suffixes=("_archived", "_rerun"))
        for r in j.itertuples():
            rows.append({"table": t, "mark": r.mark, "cell": getattr(r, key), "archived": r.mean_archived,
                         "rerun_with_cre": r.mean_rerun, "abs_diff": abs(r.mean_archived - r.mean_rerun)})
    ma = pd.read_csv(ARC / "matched_contrasts.tsv", sep="\t")
    mb = pd.read_csv(OUT / "compartment_cre_ub_ring1b_matched.tsv", sep="\t")
    mb = mb[mb.version == "with_cre"]
    j = ma[ma.mark.isin(["ub", "ring1b"])].merge(mb, on=["focal", "pc", "mark", "age"], suffixes=("_archived", "_rerun"))
    for r in j.itertuples():
        rows.append({"table": "matched_" + r.focal, "mark": r.mark, "cell": r.pc, "archived": r.mean_archived,
                     "rerun_with_cre": r.mean_rerun, "abs_diff": abs(r.mean_archived - r.mean_rerun)})
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "o3_anchor.tsv", sep="\t", index=False)
    print(df.round(5).to_string(index=False))
    print("cells compared:", len(df), "max abs diff:", df.abs_diff.max())


if __name__ == "__main__":
    main()
