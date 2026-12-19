# research/reviews/opus_audit/gst_young/verify/code/bound_check.py
"""GY1: recompute the background-corrected bound on the P13 effect at the 6,418 lab adult-up sites from the
independent featureCounts matrix, under three definitions of background density:
  total : autosomal fragments / total autosomal length (auditor's definition, mm10 .fai lengths incl. N)
  nonN  : autosomal fragments / non-N autosomal bases (counted here from the mm10 FASTA)
  out   : fragments outside all 36,413 adult regions / non-N bases outside them (peaks removed from background)
For nonN and out, region sizes are also counted in non-N bases. Variants "+frag" add each library's mean
fragment length (frag_len.py) to every region's width, scaled by the regions' non-N fraction: a fragment that
overlaps a region can start up to one fragment length before it, so the capture width exceeds the region width. The FASTA is the Bowtie2 reference named in the
BAM @PG lines; it is hard-masked (masked_ref_check.py: no sampled read-1 alignment falls on a mostly-N span).
Model (auditor's): background unchanged by genotype at that density; observed log2 lib-scale ratio r maps to a
specific-signal ratio (E * 2^r - 1) / (E - 1), with E the mean control enrichment over background.
Effects and Welch upper bounds are recomputed here from fc_effects.tsv (independent counts).
"""
from pathlib import Path

import numpy as np
import pandas as pd

SCR = Path("/data2/codex/work/scratch/opus_audit/gst_young_verify")
RES = Path(__file__).resolve().parents[1] / "results"
FA = Path("/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa")
AUT = [f"chr{i}" for i in range(1, 20)]

nonN = {}
cache = SCR / "mm10_aut_nonN.tsv"
if cache.exists():
    nonN = pd.read_csv(cache, sep="\t", index_col=0).nonN.to_dict()
else:
    tot = {}
    cur = None
    with open(FA, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                cur = line[1:].split()[0].decode()
                continue
            if cur in AUT:
                s = line.rstrip()
                tot[cur] = tot.get(cur, 0) + len(s)
                nonN[cur] = nonN.get(cur, 0) + len(s) - s.count(b"N") - s.count(b"n")
    pd.DataFrame({"len": tot, "nonN": nonN}).to_csv(cache, sep="\t")
aut_len = 0
fai = pd.read_csv(str(FA) + ".fai", sep="\t", header=None, index_col=0)
aut_len = int(fai.loc[AUT, 1].sum())
aut_nonN = int(sum(nonN[c] for c in AUT))
print("autosomal length", aut_len, "non-N", aut_nonN)

M = pd.read_csv(SCR / "fc_adult_autosomal.tsv.gz", sep="\t")
L = pd.read_csv(RES / "fc_libraries.tsv", sep="\t", dtype={"run": str})
E = pd.read_csv(RES / "fc_effects.tsv", sep="\t")
up = (M.FDR < 0.05) & (M.Fold > 0)
bp_up = int((M.End - M.Start + 1)[up].sum())
bp_all = int((M.End - M.Start + 1).sum())
import pysam
_fa = pysam.FastaFile(str(FA))
def nonN_bp(mask):
    t = 0
    for c, s0, e0 in M.loc[mask.values, ["Chr", "Start", "End"]].itertuples(index=False):
        q = _fa.fetch(c, s0 - 1, e0).upper(); t += len(q) - q.count("N")
    return t
nbp_up = nonN_bp(up)
nbp_all = nonN_bp(pd.Series(True, index=M.index))
print("lab_up bp", bp_up, "non-N", nbp_up, "; all regions bp", bp_all, "non-N", nbp_all)
cnt_up = M.loc[up, L.lib].sum(axis=0).values
cnt_all = M[L.lib].sum(axis=0).values
dens = {"total": L.tot_aut.values / aut_len, "nonN": L.tot_aut.values / aut_nonN,
        "out": (L.tot_aut.values - cnt_all) / (aut_nonN - nbp_all)}
FL = pd.read_csv(RES / "fragment_lengths.tsv", sep="\t")
import re as _re
def _lib(n):
    m = _re.match(r"(\d{6})_index_\d+_Bap1_Math1_(P12|P13|P90|adult)_(ctrl|mut)(\d)", n)
    run, age, g, r = m.groups()
    grp = age if age in ("P12", "P13") else f"a{run}"
    return f"{grp}_{g}{r}"
FL["lib"] = FL.bam.map(_lib)
fl = FL.set_index("lib").loc[L.lib].mean_frag.values
n_up = int(up.sum())
ext = n_up * (fl - 1) * (nbp_up / bp_up)
dens["nonN+frag"] = dens["nonN"]; dens["out+frag"] = dens["out"]
rbp = {"total": bp_up, "nonN": nbp_up, "out": nbp_up, "nonN+frag": nbp_up + ext, "out+frag": nbp_up + ext}
rows = []
for bg, dv in dens.items():
    enr = (cnt_up / rbp[bg]) / dv
    for g in ["a250917", "a260404", "a250724", "P13", "P12"]:
        Ec = enr[((L.grp == g) & (L.genotype == "ctrl")).values].mean()
        e = E[(E.site_set == "lab_up") & (E.scale == "lib") & (E.run == g)].iloc[0]
        for which, r in (("point", e.effect), ("upper95", e.hi)):
            if pd.isna(r):
                continue
            num = Ec * 2 ** r - 1
            rows.append(dict(background=bg, run=g, ctrl_enrichment=Ec, which=which, observed_log2=r,
                             specific_log2=np.log2(num / (Ec - 1)) if num > 0 else -np.inf))
B = pd.DataFrame(rows)
# ratio of P13 bound to each adult specific effect
for bg in dens:
    p13 = B[(B.background == bg) & (B.run == "P13") & (B.which == "upper95")].specific_log2.iloc[0]
    for a in ("a250917", "a260404", "a250724"):
        ad = B[(B.background == bg) & (B.run == a) & (B.which == "point")].specific_log2.iloc[0]
        B.loc[len(B)] = dict(background=bg, run=f"ratio P13 upper95 / {a} point", ctrl_enrichment=np.nan, which="ratio",
                             observed_log2=np.nan, specific_log2=p13 / ad)
pd.set_option("display.width", 200)
print(B.to_string())
B.to_csv(RES / "bound_check.tsv", sep="\t", index=False)
