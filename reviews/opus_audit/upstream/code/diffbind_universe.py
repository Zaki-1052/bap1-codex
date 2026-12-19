# research/reviews/opus_audit/upstream/code/diffbind_universe.py
"""Audit check (upstream unit, item 4): identify the input libraries of the adult H2AK119ub DiffBind
run behind the full-peak overlays. The export (repos/mariner_hi-c/peaks/diffbind/
K119ub_diffbind_results_summit_appended_ap.txt; identical calls to the full-peak workbook per
paper/evidence/workbooks.tsv) has Peak_* = DiffBind consensus intervals. DiffBind's default consensus
(minOverlap = 2) is the union of overlapping peaks across ALL samples (control and mutant), kept when
>= 2 samples contribute. Reconstruct that rule from the per-library SEACR calls listed in the lab sample
sheets (6 v 6 K119ubsamples_instance.csv and 4 v 4 K119ubsamples_instance_v3.csv) and compare.
Output: results/diffbind_universe.tsv
"""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from consensus_provenance import jaccard, n_exact, read, rule_merge_k  # noqa: E402

EXPORT = Path("/data2/codex/repos/mariner_hi-c/peaks/diffbind/K119ub_diffbind_results_summit_appended_ap.txt")
SHEETS = {"6v6": Path("/data2/rs_256/workdir/DPA/samplesheets/K119ubsamples_instance.csv"),
          "4v4_v3": Path("/data2/rs_256/workdir/DPA/samplesheets/K119ubsamples_instance_v3.csv")}
OUT = Path(__file__).resolve().parents[1] / "results"
CHROMS = [f"chr{i}" for i in range(1, 20)] + ["chrX"]


def main():
    x = pd.read_csv(EXPORT, sep="\t")
    x = x[x.Peak_Chr.isin(CHROMS)]
    univ = pd.DataFrame({"chrom": x.Peak_Chr, "start": x.Peak_Start - 1, "end": x.Peak_End})  # one-based inclusive -> BED
    print("export rows (chr1-19,X):", len(univ), flush=True)
    rows = []
    for name, sheet in SHEETS.items():
        s = pd.read_csv(sheet, encoding="utf-8-sig")
        libs = [read(p) for p in s.Peaks]
        print(name, len(libs), "peak files;", s.Condition.value_counts().to_dict(), flush=True)
        for k in (1, 2, 3):
            r = rule_merge_k(libs, k)
            j = jaccard(r, univ)[0]
            ex = n_exact(r, univ, tol=1)
            rows.append({"sheet": name, "n_samples": len(libs), "minOverlap": k, "n_intervals": len(r),
                         "export_intervals": len(univ), "bp_jaccard": round(j, 4), "export_matched_pm1": ex})
            print(rows[-1], flush=True)
    pd.DataFrame(rows).to_csv(OUT / "diffbind_universe.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
