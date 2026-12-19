# research/reviews/opus_audit/gst_young/code/pca.py
"""PCA of the young GST libraries (P13 5 v 5; P12 2 v 2) and of all 30 libraries.

log2 CPM (library-size, autosomal q15 fragments; prior count 1) on the 5,000 most variable regions within
the libraries analysed. Region sets: the lab's adult regions and P13 windows. Reports PC1-PC3 scores and
variance explained, plus the correlation of PC scores with genotype (point-biserial) and with SEACR peak counts
(the lab bed_files_QC_summary.csv for P13), to check for a hidden batch among P13 controls 2-4 (about 200k
SEACR peaks each versus 52-83k in the other seven libraries).
Output: results/pca_scores.tsv, results/pca_variance.tsv
"""
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parents[1]
RES = HERE / "results"
SCR = Path("/data2/codex/work/scratch/opus_audit/gst_young")
lib = pd.read_csv(RES / "library_table.tsv", sep="\t", dtype={"batch": str})
lib["grp"] = np.where(lib.stage == "adult", "a" + lib.batch, lib.stage)
qc = pd.read_csv("/data2/rs_256/workdir/DPA/MeCP2/MeCP2_P13/bed_files_QC_summary.csv")
qc["idx"] = qc.file.str.extract(r"index_(\d+)_")[0].astype(int)
lib["idx"] = lib.bam.str.extract(r"index_(\d+)_")[0].astype(int)
lib = lib.merge(qc[["idx", "n_peaks"]].rename(columns={"n_peaks": "seacr_peaks_P13run"}), on="idx", how="left")

scores, var = [], []
for setname in ("adult", "p13"):
    C = pd.read_parquet(SCR / f"counts_{setname}_q15.parquet").set_index("rid")
    for label, tracks in (("P13", lib[lib.stage == "P13"].track), ("P12", lib[lib.stage == "P12"].track),
                          ("all30", lib.track)):
        X = C[tracks].astype(float)
        cpm = np.log2((X + 1) / lib.set_index("track").loc[tracks, "aut_frag_q15"].values * 1e6)
        cpm = cpm[(X.sum(axis=1) >= 10 * len(tracks))]
        top = cpm.loc[cpm.var(axis=1).sort_values(ascending=False).index[:5000]]
        Z = top.sub(top.mean(axis=1), axis=0).T.values
        U, S, Vt = np.linalg.svd(Z, full_matrices=False)
        ve = S ** 2 / (S ** 2).sum()
        for i in range(3):
            var.append(dict(set=setname, libs=label, pc=i + 1, var_explained=ve[i]))
        L = lib.set_index("track").loc[tracks]
        g = (L.genotype == "mut").astype(float).values
        for j, t in enumerate(tracks):
            scores.append(dict(set=setname, libs=label, track=t, grp=L.loc[t, "grp"], genotype=L.loc[t, "genotype"],
                               seacr_peaks_P13run=L.loc[t, "seacr_peaks_P13run"],
                               PC1=U[j, 0] * S[0], PC2=U[j, 1] * S[1], PC3=U[j, 2] * S[2]))
        for i in range(3):
            pcs = U[:, i] * S[i]
            var.append(dict(set=setname, libs=label, pc=f"r_genotype_PC{i+1}", var_explained=float(np.corrcoef(pcs, g)[0, 1])))
P = pd.DataFrame(scores)
V = pd.DataFrame(var)
P.to_csv(RES / "pca_scores.tsv", sep="\t", index=False)
V.to_csv(RES / "pca_variance.tsv", sep="\t", index=False)
pd.set_option("display.width", 200)
print(V.to_string())
print(P[P.libs != "all30"].to_string())
print(P[P.libs == "all30"].groupby(["set", "grp", "genotype"])[["PC1", "PC2", "PC3"]].mean().to_string())
