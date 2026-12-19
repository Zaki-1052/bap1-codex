# research/reviews/opus_audit/upstream/code/diffbind_universe_peaksets.py
"""Follow-up to diffbind_universe.py: the lab also ran DiffBind with a user-supplied peakset
(ap_ml_diffbind_peaklist.R; 'peaksonly' sample sheets have no Peaks column). Test whether the adult
H2AK119ub export's Peak_* universe equals one of the Epi consensus files.
Output: results/diffbind_universe_peaksets.tsv
"""
import sys
from pathlib import Path

import bioframe as bf
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from consensus_provenance import EPI, jaccard, n_exact, read  # noqa: E402

EXPORT = Path("/data2/codex/repos/mariner_hi-c/peaks/diffbind/K119ub_diffbind_results_summit_appended_ap.txt")
OUT = Path(__file__).resolve().parents[1] / "results"
CHROMS = [f"chr{i}" for i in range(1, 20)] + ["chrX"]


def main():
    x = pd.read_csv(EXPORT, sep="\t")
    x = x[x.Peak_Chr.isin(CHROMS)]
    univ = pd.DataFrame({"chrom": x.Peak_Chr, "start": x.Peak_Start - 1, "end": x.Peak_End})
    rows = []
    cands = {f: read(EPI / f) for f in ["K119ub_consensus.bed", "K119ub_consensus_v3.bed", "K119ub_ctrl.bed",
                                        "K119ub_mut.bed", "K119ub_ctrl_v3.bed", "K119ub_mut_v3.bed"]}
    cands["K119ub_ctrl.bed+K119ub_mut.bed merged"] = bf.merge(pd.concat([cands["K119ub_ctrl.bed"], cands["K119ub_mut.bed"]]))[["chrom", "start", "end"]]
    for name, c in cands.items():
        c = c[c.chrom.isin(CHROMS)]
        rows.append({"candidate": name, "n_intervals": len(c), "export_intervals": len(univ),
                     "bp_jaccard": round(jaccard(c, univ)[0], 4), "export_matched_pm1": n_exact(c, univ, 1)})
        print(rows[-1], flush=True)
    pd.DataFrame(rows).to_csv(OUT / "diffbind_universe_peaksets.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
