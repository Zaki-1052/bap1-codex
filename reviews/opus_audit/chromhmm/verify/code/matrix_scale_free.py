# research/reviews/opus_audit/chromhmm/verify/code/matrix_scale_free.py
"""Scale-free state contrasts inside each deepTools matrix set (addison_ 4v4, Bullarda__ 6v6), compared with raw
fragments. Per library: ratio of mean signal in state A matrix to state B matrix (same sample label, same matrix
set); a per-library normalization constant cancels. Effect = log2(mean mutant ratio / mean control ratio),
the same estimator as scale_free.py on fragments. Fragment values for libraries 1-4 are added for the 4v4 set."""
import numpy as np
import pandas as pd

R = "/data2/codex/research/reviews/opus_audit/chromhmm/verify/results"
lib = pd.concat([pd.read_csv(f"{R}/{f}", sep="\t") for f in
                 ["matrix_scale_libraries.tsv", "matrix_scale_addison_s12_libraries.tsv", "matrix_scale_s2_libraries.tsv"]])
lib = lib[lib.label.str.startswith("H2AK119ub")]


def key(m):
    st = "S3" if "state3" in m else ("S12" if "activeenhancer" in m else ("S2" if "state2" in m else None))
    return ("addison" if m.startswith("matrix_addison") else "Bullarda"), st


lib[["set", "state"]] = lib.matrix.apply(lambda m: pd.Series(key(m)))
fr = pd.read_csv(f"{R}/fragment_counts.tsv", sep="\t")
fr["num"] = fr.public_name.str.extract(r"(\d)$")[0].astype(int)
rows = []
for a, b in [("S3", "S12"), ("S3", "S2")]:
    for s, g in lib.groupby("set"):
        pa = g[g.state == a].set_index("label")
        pb = g[g.state == b].set_index("label")
        if pa.empty or pb.empty:
            continue
        for col in ["window", "centre"]:
            r = (pa[col] / pb[col]).rename("r").to_frame().join(pa[["genotype", "date"]])
            eff = np.log2(r[r.genotype == "mut"].r.mean() / r[r.genotype == "ctrl"].r.mean())
            rows.append(dict(contrast=f"{a}/{b}", source=f"matrix_{s}", region=col, n=len(r), log2_mut_ctrl=eff))
    for nset, sub in [("fragments_6v6", fr), ("fragments_4v4", fr[fr.num <= 4])]:
        r = sub[f"{a}_win"] / sub[f"{b}_win"]
        eff = np.log2(r[sub.genotype == "mut"].mean() / r[sub.genotype == "ctrl"].mean())
        rows.append(dict(contrast=f"{a}/{b}", source=nset, region="window", n=len(sub), log2_mut_ctrl=eff))
out = pd.DataFrame(rows)
out.to_csv(f"{R}/matrix_scale_free.tsv", sep="\t", index=False, float_format="%.4f")
print(out.to_string(index=False))
