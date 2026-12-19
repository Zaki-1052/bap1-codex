# research/reviews/opus_audit/genotype_sweep_chromatin/finalize.py
"""Add the cross-cohort comparison (fastq_compare.tsv) to genotype_chromatin.tsv for the 260812
libraries, which have no same-mark partner in their own set. Same two-reference rule as
analyze.two_ref_class, with the adult cohort of the same mark as both references, required to
agree on flank A and flank B. Run after analyze.py and fastq_compare.py."""
from pathlib import Path
import numpy as np
import pandas as pd
OUT = Path(__file__).resolve().parent
g = pd.read_csv(OUT / "genotype_chromatin.tsv", sep="\t", dtype={"batch": str})
x = pd.read_csv(OUT / "fastq_compare.tsv", sep="\t")
for col in ["xref_ctrl_retB", "xref_ctrl_retB_lo", "xref_ctrl_retB_hi", "xref_mut_retB", "xref_mut_retB_lo", "xref_mut_retB_hi"]:
    g[col] = np.nan
g["xref_class"] = ""
for lib, s in x.groupby("library"):
    cls = {}
    for fl in ["A", "B"]:
        c = s[(s.reference == "adult_ctrl") & (s.flank == fl)].iloc[0]
        m = s[(s.reference == "adult_mut") & (s.flank == fl)].iloc[0]
        below_c, above_m = c.hi < 1, m.lo > 1
        cls[fl] = ("between" if below_c and above_m else "mutant_level" if below_c else
                   "control_level" if above_m else "unresolved")
        if fl == "B":
            i = g.library == lib
            g.loc[i, ["xref_ctrl_retB", "xref_ctrl_retB_lo", "xref_ctrl_retB_hi"]] = [c.odds_ratio, c.lo, c.hi]
            g.loc[i, ["xref_mut_retB", "xref_mut_retB_lo", "xref_mut_retB_hi"]] = [m.odds_ratio, m.lo, m.hi]
    k = cls["A"] if cls["A"] == cls["B"] else "flanks_disagree"
    i = g.library == lib
    g.loc[i, "xref_class"] = k
    lab = g.loc[i, "label"].iloc[0]
    if (lab == "mut" and k == "control_level") or (lab == "ctrl" and k == "mutant_level"):
        g.loc[i, "verdict"] = "MISMATCH_bap1_cross_cohort_cre_uninformative"
    elif (lab == "ctrl" and k == "control_level") or (lab == "mut" and k == "mutant_level"):
        g.loc[i, "verdict"] = "consistent_cross_cohort"
    else:
        g.loc[i, "verdict"] = "unresolved_cross_cohort"
g.to_csv(OUT / "genotype_chromatin.tsv", sep="\t", index=False, float_format="%.4g")
print(g[g.library.isin(x.library.unique())][["library", "label", "core", "flank_B", "xref_ctrl_retB", "xref_ctrl_retB_lo",
      "xref_ctrl_retB_hi", "xref_mut_retB", "xref_mut_retB_lo", "xref_mut_retB_hi", "xref_class", "verdict"]].to_string(index=False))
print(g.verdict.value_counts().to_string())
