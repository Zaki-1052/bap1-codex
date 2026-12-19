# research/reviews/opus_audit/crossmark_diffbind/code/colocalization.py
# Added after the factorial (post hoc). Within the same control H3K27ac peaks, do the H3K27me3
# increases (4C) sit at peaks that lose H3K27ac (lab K27ac_inK27ac table), and does that hold on a
# centred scale (edgeR TMM, ~date + genotype)? Same question for ATAC decreases (S6G).
# Uses per-peak results written by factorial.R (q0 variant = DiffBind emulation counts).
import sys
from pathlib import Path
import numpy as np
import pandas as pd
RES = Path(__file__).resolve().parents[1] / "results"

def calls(df, arm):
    if arm == "lab":
        f, q = df.lab_Fold, df.lab_FDR
    else:
        f, q = df[f"{arm}_logFC"], df[f"{arm}_FDR"]
    return np.where(q < 0.05, np.sign(f), 0)

def main():
    ac = pd.read_csv(RES / "per_peak_K27ac_inK27ac_q0.tsv.gz", sep="\t").set_index("peak_id")
    rows = []
    for other in ("K27me3_inK27ac", "ATAC_inK27ac"):
        o = pd.read_csv(RES / f"per_peak_{other}_q0.tsv.gz", sep="\t").set_index("peak_id")
        common = o.index.intersection(ac.index)
        for arm in ("lab", "D_full_g", "E_tmm_dg", "E_bg_dg"):
            a = pd.Series(calls(ac.loc[common], arm), index=common)
            b = pd.Series(calls(o.loc[common], arm), index=common)
            for ac_cls, lab_name in ((-1, "H3K27ac down"), (0, "H3K27ac n.s."), (1, "H3K27ac up")):
                m = a == ac_cls
                rows.append(dict(other=other, arm=arm, h3k27ac_class=lab_name, n=int(m.sum()),
                                 other_up=int((b[m] == 1).sum()), other_down=int((b[m] == -1).sum()),
                                 frac_up=round(float((b[m] == 1).mean()), 4), frac_down=round(float((b[m] == -1).mean()), 4)))
    out = pd.DataFrame(rows); out.to_csv(RES / "colocalization.tsv", sep="\t", index=False)
    print(out.to_string(index=False))

if __name__ == "__main__":
    sys.exit(main())
