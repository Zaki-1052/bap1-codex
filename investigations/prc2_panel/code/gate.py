# research/investigations/prc2_panel/code/gate.py
"""A22 step 2, the pre-stated IP-quality gate (hypotheses.md A22 amendments).

Per library: enrichment over readable territory e_c = (signal share of class c) / (territory share of c),
for the seven O1 classes and the DiffBind overlays. Gate per antibody: both controls >= 2.0 in
H3K27me3-only domains and in bivalent bins (IgG maximum 1.37). Preparation check: Spearman between the
260522 RING1B control log-enrichment profile (seven classes) and the mean of the three 260810 RING1B
controls (fragment-based, other_assays/results/library_enrichment.tsv) >= 0.8, and bivalent >= 5.
No genotype contrast is computed here.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

HERE = Path(__file__).resolve().parents[1]
SEG = Path("/data2/codex/work/retained/opus/me3_matching_segments")
SIG = Path("/data2/codex/work/retained/opus/prc2_panel/signal")
REF = Path("/data2/codex/research/investigations/ub_composition/other_assays/results/library_enrichment.tsv")
CL = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only"]
ABS = ["EZH2", "SUZ12", "JARID2", "RING1B"]
LIBS = [f"{a}_{g}{n}" for a in ABS for g in ("ctrl", "mut") for n in (1, 2)]

S = pd.read_parquet(SEG / "segments.parquet", columns=["lab", "ovl", "n_bins"])
lab, ovl, q = S.lab.to_numpy(), S.ovl.to_numpy(), S.n_bins.to_numpy().astype(float)
GROUPS = {c: lab == i for i, c in enumerate(CL)}
GROUPS.update({"quiet": lab <= 1, "ov_up": ovl == 1, "ov_down": ovl == 2, "ov_invariant": ovl == 3,
               "active_up": (lab == 4) & (ovl == 1), "active_none": (lab == 4) & (ovl == 0),
               "active_inv": (lab == 4) & (ovl == 3)})
TERR = {g: q[m].sum() / q.sum() for g, m in GROUPS.items()}


def enrichment(x):
    tot = x.sum()
    return {g: (x[m].sum() / tot) / TERR[g] for g, m in GROUPS.items()}


rows = []
for lib in LIBS:
    x = np.load(SIG / f"{lib}.npy")
    ab, rest = lib.split("_")
    rows.append({"library": lib, "antibody": ab, "genotype": rest[:-1], "animal": rest, **enrichment(x)})
for i in (1, 3, 5):  # method positive controls (same code on known-good 260810 RING1B base tracks)
    lib = f"POS_RING1B_260810_ctrl_idx{i}"
    rows.append({"library": lib, "antibody": "POS_RING1B_260810", "genotype": "ctrl", "animal": f"idx{i}",
                 **enrichment(np.load(SIG / f"{lib}.npy"))})
E = pd.DataFrame(rows)
E.to_csv(HERE / "results/enrichment.tsv", sep="\t", index=False)

gate = []
for ab in ABS + ["POS_RING1B_260810"]:
    c = E[(E.antibody == ab) & (E.genotype == "ctrl")]
    gate.append({"antibody": ab, "min_ctrl_me3_only": c.me3_only.min(), "min_ctrl_bivalent": c.bivalent.min(),
                 "pass": bool((c.me3_only >= 2.0).all() and (c.bivalent >= 2.0).all())})
G = pd.DataFrame(gate)

ref = pd.read_csv(REF, sep="\t").drop_duplicates("sample")
ref = ref[(ref.date.astype(str) == "260810") & (ref.genotype == "ctrl")]
refp = np.log(ref[[f"e_{c}" for c in CL]].mean().to_numpy())
prep = []
for _, r in E[(E.antibody == "RING1B") & (E.genotype == "ctrl")].iterrows():
    prof = np.log(r[CL].to_numpy(float))
    prep.append({"library": r.library, "spearman_vs_260810": spearmanr(prof, refp)[0],
                 "bivalent": r.bivalent, "me3_only": r.me3_only, "active": r.active})
P = pd.DataFrame(prep)
P["pass"] = (P.spearman_vs_260810 >= 0.8) & (P.bivalent >= 5)
G.to_csv(HERE / "results/gate.tsv", sep="\t", index=False)
P.to_csv(HERE / "results/prep_check.tsv", sep="\t", index=False)
print("260810 RING1B control mean enrichment:", dict(zip(CL, np.round(np.exp(refp), 2))), "n =", len(ref))
print(E[["library"] + CL + ["ov_up", "active_up", "active_none"]].round(2).to_string(index=False))
print(G.round(2).to_string(index=False))
print(P.round(3).to_string(index=False))
