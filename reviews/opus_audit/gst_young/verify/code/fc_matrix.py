# research/reviews/opus_audit/gst_young/verify/code/fc_matrix.py
"""Turn the independent featureCounts output into (1) an autosomal region x library count matrix with sample
labels parsed from the BAM file names, (2) per-library totals from the whole-chromosome features, and
(3) aggregate young/adult genotype effects at the lab's adult-changed sites (library-size scale).

Labels come from the BAM names only (run date prefix, age token P12/P13/P90/adult, ctrl/mut, replicate).
Site sets come from the lab's archived adult table: lab_up = FDR<0.05 & Fold>0, lab_down = FDR<0.05 & Fold<0,
lab_ns = FDR>0.5, autosomes only.
Effect per run = mean(log2 share) in mutants - mean in controls; share = fragments in set / autosomal fragments.
Welch interval across libraries; exact relabelling p for runs with >= 2 per group.
"""
import itertools
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

SCR = Path("/data2/codex/work/scratch/opus_audit/gst_young_verify")
RES = Path(__file__).resolve().parents[1] / "results"
AUT = [f"chr{i}" for i in range(1, 20)]

fc = pd.read_csv(SCR / "fc_adult.txt", sep="\t", comment="#")
bams = [c for c in fc.columns if c.endswith(".bam")]
assert len(bams) == 30


def label(p):
    n = Path(p).name
    m = re.match(r"(\d{6})_index_(\d+)_Bap1_Math1_(P12|P13|P90|adult)_(ctrl|mut)(\d)_GST-MeCP2", n)
    assert m, n
    run, idx, age, geno, rep = m.groups()
    stage = "adult" if age in ("P90", "adult") else age
    grp = f"a{run}" if stage == "adult" else stage
    return dict(bam=p, run=run, index=int(idx), age_token=age, stage=stage, genotype=geno, rep=int(rep), grp=grp,
                lib=f"{grp}_{geno}{rep}")


L = pd.DataFrame([label(b) for b in bams])
whole = fc[fc.Geneid.str.startswith("WHOLE_")].set_index("Geneid")[bams]
L["tot_aut"] = [int(whole.loc[[f"WHOLE_{c}" for c in AUT], b].sum()) for b in bams]
L["tot_autX"] = [int(whole.loc[[f"WHOLE_{c}" for c in AUT + ["chrX"]], b].sum()) for b in bams]
reg = fc[~fc.Geneid.str.startswith("WHOLE_")].copy()
lab = pd.read_csv(SCR / "adult_regions_lab.tsv", sep="\t")
reg = reg.merge(lab[["GeneID", "Fold", "FDR"]], left_on="Geneid", right_on="GeneID", how="left")
assert reg.FDR.notna().all()
reg = reg[reg.Chr.isin(AUT)].reset_index(drop=True)
print("autosomal regions", len(reg))
M = reg[bams].copy()
M.columns = L.lib.values
L["in_regions"] = M.sum(axis=0).values
L["frip_adult_regions"] = L.in_regions / L.tot_aut
L.drop(columns=["bam"]).assign(bam=L.bam.map(lambda p: Path(p).name)).to_csv(RES / "fc_libraries.tsv", sep="\t", index=False)
out = pd.concat([reg[["Geneid", "Chr", "Start", "End", "Fold", "FDR"]], M], axis=1)
out.to_csv(SCR / "fc_adult_autosomal.tsv.gz", sep="\t", index=False)
print(L[["lib", "run", "stage", "genotype", "tot_aut", "frip_adult_regions"]].to_string())

SETS = {"lab_up": (reg.FDR < 0.05) & (reg.Fold > 0), "lab_down": (reg.FDR < 0.05) & (reg.Fold < 0), "lab_ns": reg.FDR > 0.5}
rows = []
for sname, mask in SETS.items():
    s = M.loc[mask.values].sum(axis=0)
    lshare = np.log2(s.values / L.tot_aut.values)
    lrel = np.log2(s.values / M.loc[SETS["lab_ns"].values].sum(axis=0).values)
    for scale, v in (("lib", lshare), ("rel", lrel)):
        if sname == "lab_ns" and scale == "rel":
            continue
        for g in ["a250917", "a250724", "a260404", "P13", "P12"]:
            c = v[(L.grp == g).values & (L.genotype == "ctrl").values]
            m = v[(L.grp == g).values & (L.genotype == "mut").values]
            eff = m.mean() - c.mean()
            row = dict(site_set=sname, n_sites=int(mask.sum()), scale=scale, run=g, n_ctrl=len(c), n_mut=len(m), effect=eff)
            if len(c) >= 2 and len(m) >= 2:
                va, vb = m.var(ddof=1) / len(m), c.var(ddof=1) / len(c)
                df = (va + vb) ** 2 / (va ** 2 / (len(m) - 1) + vb ** 2 / (len(c) - 1))
                w = stats.t.ppf(0.975, df) * np.sqrt(va + vb)
                allv = np.concatenate([c, m])
                null = []
                for idx in itertools.combinations(range(len(allv)), len(m)):
                    k = np.zeros(len(allv), bool); k[list(idx)] = True
                    null.append(allv[k].mean() - allv[~k].mean())
                null = np.array(null)
                row.update(lo=eff - w, hi=eff + w, welch_df=df, relabel_n=len(null),
                           relabel_p=float((np.abs(null) >= abs(eff) - 1e-12).mean()))
            rows.append(row)
E = pd.DataFrame(rows)
E.to_csv(RES / "fc_effects.tsv", sep="\t", index=False)
pd.set_option("display.width", 200)
print(E.to_string())
