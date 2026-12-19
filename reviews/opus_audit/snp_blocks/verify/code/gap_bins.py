# research/reviews/opus_audit/snp_blocks/verify/code/gap_bins.py
"""Where does the control flank signal end in chr8:43-50 Mb? 0.5 Mb bins, union sites ALT in 1-5 classical strains
(not lab-N), per-site depth capped at 20. Groups: flank-carrying controls (ATACctrl2, ATACctrl3, RNAseqLateCtrl1,
RNAseqLateCtrl7, H3K27me3LateCtrl1, H3K27me1LateCtrl2, H3K27me1LateCtrl4), other controls (excluding the Cre-positive
control animal RNAseqLateCtrl6/H2AK119ubLateCtrl3), the Cre-positive control, mutants excluding ATACmut1, ATACmut1.
Also k>=6 sites for comparison where available. Written after seeing the 46-48 Mb intermediate controls.
Usage: python gap_bins.py <scratch_dir>
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
W = Path(sys.argv[1])
L = pd.read_csv("/data2/codex/research/reviews/opus_audit/snp_blocks/results/libraries.tsv", sep="\t")
U = pd.read_parquet(W / "sites_v.parquet")
U = U[(U.chrom == "chr8") & (U.pos1 > 43e6) & (U.pos1 <= 50.5e6) & ~U.labN & ~U.b6sub_alt & (U.n_classical >= 1)]
flank = ["ATACctrl2", "ATACctrl3", "RNAseqLateCtrl1", "RNAseqLateCtrl7", "H3K27me3LateCtrl1", "H3K27me1LateCtrl2", "H3K27me1LateCtrl4"]
crepos = ["RNAseqLateCtrl6", "H2AK119ubLateCtrl3"]
grp = {}
for r in L.itertuples():
    if r.genotype == "mut":
        grp[r.lib] = "ATACmut1" if r.lib == "ATACmut1" else "mutants"
    elif r.genotype == "ctrl":
        grp[r.lib] = "flank_ctrl" if r.lib in flank else ("crepos_ctrl" if r.lib in crepos else "other_ctrl")
bi = {"A": 0, "C": 1, "G": 2, "T": 3}
parts = []
for lib, g in grp.items():
    d = pd.read_csv(W / "pile_regional" / f"{lib}.tsv.gz", sep="\t").merge(U, on=["chrom", "pos1"])
    M = d[["A", "C", "G", "T"]].to_numpy()
    nalt = M[np.arange(len(d)), d.alt.map(bi)]; n = nalt + M[np.arange(len(d)), d.ref.map(bi)]
    c = np.minimum(1.0, 20.0 / np.maximum(n, 1))
    parts.append(pd.DataFrame({"grp": g, "bin": ((d.pos1 - 1) // 500_000) / 2, "cls": np.where(d.n_classical >= 6, "k6", "k1_5"),
                               "a": nalt * c, "nn": n * c}))
D = pd.concat(parts)
T = D.groupby(["cls", "bin", "grp"])[["a", "nn"]].sum()
T["alt"] = T.a / T.nn
out = T.alt.unstack("grp").round(3)
out = out.join(T.nn.unstack("grp").add_prefix("reads_").round(0))
pd.set_option("display.width", 250)
print(out.to_string())
out.to_csv("results/gap_bins.tsv", sep="\t")
