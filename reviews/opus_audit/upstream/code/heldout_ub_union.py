# research/reviews/opus_audit/upstream/code/heldout_ub_union.py
"""Size-matched in-sample vs held-out test for the ACTUAL construction of Epi/K119ub_ctrl.bed.

consensus_subsets.py showed K119ub_ctrl.bed = union (k>=1) of two control SEACR calls:
240103 ctrl_1 (date 2024-01-03) and 240725 ctrl-1 (date 2024-07-25); all 33,258 intervals match +-1 bp.
So for dates 2024-01-03 and 2024-07-25 the ub_other/flank/quiet classes were selected on a library
that is also compared; for 2023-09-27 and 2025-05-14 they were not.
Design (same rule, same size = union of two control libraries):
  U_A = 240103 ctrl_1  U  240725 ctrl-1      (rebuilt; in-sample for 2024-01-03, 2024-07-25)
  U_B = 230927 ctrl    U  250514 ctrl1       (in-sample for 2023-09-27, 2025-05-14)
  U_C = 230927 ctrl    U  250514 ctrl2       (second out-of-sample alternative for 2024 dates)
For each date: effect(in-sample union) - effect(out-of-sample union) estimates the selection effect.
Outputs: results/heldout_ub_union_effects.tsv
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from consensus_provenance import D, read as read_peaks, rule_multi_k  # noqa: E402
from heldout_ub_classes import (CHROMS, EPI, GAPS, GENES, LABELS, META, OUT, bed3, build, counts_for,  # noqa: E402
                                effects)

L = {
    "c230927": "230927_i_3_BAP1_P56_ctrl_H2AK119ub_S5_aligned_reads_treat.stringent.sort_subtracted.bed",
    "c240103": "240103_index_1_BAP1_P68_ctrl_1_H2AK119ub_S10_L001_aligned_reads_treat.stringent.sort_subtracted.bed",
    "c240725_1": "240725-index-1-BAP1-P51-ctrl-1-H2AK119ub_S1_L007_aligned_reads_treat.stringent.sort_subtracted.bed",
    "c250514_1": "250514_index_33_Bap1_P60_ctrl1_H2AK119ub_S5_L002_aligned_reads_treat.stringent.sort_subtracted.bed",
    "c250514_2": "250514_index_35_Bap1_P60_ctrl2_H2AK119ub_S7_L002_aligned_reads_treat.stringent.sort_subtracted.bed",
}
SETS = {"U_A": ["c240103", "c240725_1"], "U_B": ["c230927", "c250514_1"], "U_C": ["c230927", "c250514_2"]}
INSAMPLE = {"2023-09-27": ("U_B", ["U_A"]), "2025-05-14": ("U_B", ["U_A"]),
            "2024-01-03": ("U_A", ["U_B", "U_C"]), "2024-07-25": ("U_A", ["U_B", "U_C"])}


def main():
    z = np.load(LABELS)
    base = {c: z[f"lab_{c}"] for c in CHROMS}
    rf = {c: z[f"rf_{c}"] for c in CHROMS}
    gaps = bed3(GAPS)
    genes = pd.read_csv(GENES, sep="\t").rename(columns={"Chromosome": "chrom", "Start": "start", "End": "end"})
    genes["chrom"] = "chr" + genes["chrom"].astype(str)
    fixed = {k: bed3(EPI / f) for k, f in [("me3", "K27me3_ctrl.bed"), ("ac", "K27ac_ctrl.bed"), ("k4", "K4me3_ctrl.bed"), ("atac", "ATAC_ctrl.bed")]}
    peaks = {k: read_peaks(D / v) for k, v in L.items()}
    peaks = {k: v[v.chrom.isin(CHROMS)] for k, v in peaks.items()}
    labelsets = {"orig": base}
    for s, members in SETS.items():
        labelsets[s] = build(rule_multi_k([peaks[m] for m in members], 1), base, rf, gaps, genes, fixed)
        n_ub = int(sum((labelsets[s][c] == 3).sum() for c in CHROMS))
        diff = int(sum((labelsets[s][c] != base[c]).sum() for c in CHROMS))
        print(s, members, "ub_other bins", n_ub, "bins differing from archived labels", diff, flush=True)
    meta = pd.read_csv(META, sep="\t", dtype=str)
    meta = meta[meta.public_name.str.startswith("H2AK119ubLate")]
    recs = []
    for _, r in meta.iterrows():
        cnt = counts_for(r.run_accession, labelsets)
        rec = {"public_name": r.public_name, "date": r.collection_date, "genotype": "mut" if "Mut" in r.public_name else "ctrl"}
        for k, v in cnt.items():
            rec.update({f"{k}_{c}": int(v[i]) for i, c in enumerate(["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only", "unreadable"])})
        recs.append(rec)
        print(r.public_name, flush=True)
    rec = pd.DataFrame(recs)
    rows = []
    for d, (ins, outs) in INSAMPLE.items():
        for tag in ["orig", *SETS]:
            e = effects(rec, tag, d)
            role = "in_sample" if tag == ins else ("held_out" if tag in outs else "other")
            if tag == "orig":
                role = "archived"
            rows.append({"date": d, "labels": tag, "role": role, **e})
    E = pd.DataFrame(rows)
    E.to_csv(OUT / "heldout_ub_union_effects.tsv", sep="\t", index=False)
    cols = ["quiet", "ub_other", "flank", "me3_only_minus_quiet"]
    ins = E[E.role == "in_sample"].set_index("date")[cols]
    ho = E[E.role == "held_out"].groupby("date")[cols].mean()
    diff = (ins - ho)
    print(E.round(4).to_string(index=False))
    print("\nin-sample minus held-out (same rule, same size), by date:")
    print(diff.round(4).to_string())
    print("mean over dates:", diff.mean().round(4).to_dict())


if __name__ == "__main__":
    main()
