# research/reviews/opus_audit/rederive_me3_compartment/verify/f1_class_bias.py
"""F1 follow-up: does the half-pair subset (read-1 leftmost, read-1 MAPQ) bias aggregated class shares?

For each RING1B and P12 H3K27me3 library, compare class x overlay shares (verifier counts) between the
half-pair file (work/retained/opus/fragments) and the full-pair file (work/retained/polycomb/bam_fragments):
log2(share_half / share_full). Then compare unit-level genotype effects (log2 mut/ctrl of shares)
computed on half versus full files. Large aggregated cells are the analogue of the O2 element sets.
Also report the fraction of rows passing MAPQ >= 30 and unique counts.
Usage: python f1_class_bias.py COUNTDIR OUTDIR
"""
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
CLS = ["quiet", "me3_only", "active", "other"]
OVL = ["none", "up", "down", "inv"]


def main(countdir, outdir):
    print("start", datetime.now(timezone.utc).isoformat())
    L = pd.read_csv(HERE / "libraries.tsv", sep="\t", dtype=str)
    rows = []
    for a in ["ring1b", "me3_p12"]:
        h = L[L.assay == f"{a}_half"].sort_values(["unit", "genotype", "name"]).reset_index(drop=True)
        f = L[L.assay == f"{a}_full"].sort_values(["unit", "genotype", "name"]).reset_index(drop=True)
        assert (h.unit.to_numpy() == f.unit.to_numpy()).all() and (h.genotype.to_numpy() == f.genotype.to_numpy()).all()
        for (hi, fi, unit, g) in zip(h.id, f.id, h.unit, h.genotype):
            H = np.load(Path(countdir) / f"{hi}.npz")
            F = np.load(Path(countdir) / f"{fi}.npz")
            kh, kf = H["ka"].reshape(5, 4), F["ka"].reshape(5, 4)
            th, tf = kh[:4].sum(), kf[:4].sum()
            rec = dict(assay=a, unit=unit, genotype=g, half=hi, full=fi, unique_half=int(H["n_unique"]),
                       unique_full=int(F["n_unique"]), unique_ratio=int(H["n_unique"]) / int(F["n_unique"]))
            for i, c in enumerate(CLS):
                rec[f"sh_half_{c}"] = kh[i].sum() / th
                rec[f"sh_full_{c}"] = kf[i].sum() / tf
                rec[f"log2_half_over_full_{c}"] = np.log2(rec[f"sh_half_{c}"] / rec[f"sh_full_{c}"])
            for i, c in [(2, "active")]:
                for j, o in enumerate(OVL):
                    rec[f"log2_half_over_full_{c}_{o}"] = np.log2((kh[i, j] / th) / (kf[i, j] / tf))
            rows.append(rec)
    S = pd.DataFrame(rows)
    S.to_csv(Path(outdir) / "f1_class_share_half_vs_full.tsv", sep="\t", index=False, float_format="%.6g")
    cols = [c for c in S.columns if c.startswith("log2_half_over_full")]
    print(S[["assay", "unit", "genotype", "unique_ratio"] + cols].round(4).to_string(index=False))
    print("max |log2 half/full| over libraries and cells:", float(S[cols].abs().max().max()))
    # unit-level genotype effects of class shares, half vs full
    E = []
    for (a, unit), u in S.groupby(["assay", "unit"]):
        for c in CLS:
            for v in ["half", "full"]:
                lm = np.mean(np.log2(u[u.genotype == "mut"][f"sh_{v}_{c}"]))
                lc = np.mean(np.log2(u[u.genotype == "ctrl"][f"sh_{v}_{c}"]))
                E.append(dict(assay=a, unit=unit, cls=c, version=v, effect=lm - lc))
    E = pd.DataFrame(E).pivot_table(index=["assay", "unit", "cls"], columns="version", values="effect").reset_index()
    E["full_minus_half"] = E.full - E.half
    E.to_csv(Path(outdir) / "f1_class_effects_half_vs_full.tsv", sep="\t", index=False, float_format="%.6f")
    print(E.round(4).to_string(index=False))
    print("max |full - half| class effect:", float(E.full_minus_half.abs().max()))
    print("end", datetime.now(timezone.utc).isoformat())


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
