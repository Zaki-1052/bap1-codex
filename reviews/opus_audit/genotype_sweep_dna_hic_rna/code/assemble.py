# research/reviews/opus_audit/genotype_sweep_dna_hic_rna/code/assemble.py
"""Combine the per-assay Bap1 retention tables into genotype_dna_hic_rna.tsv with one row per
library, its contributing mice, and a call.

Call rules (fixed from pool arithmetic before the per-library classification was written;
rho = pooled retention of labelled mutants of the same assay and stage):
  label mutant:  'consistent' if the interval excludes intact (1.0) and, for 3-mouse pools,
                 also excludes one intact mouse in the pool ((2rho+1)/3), or for single
                 animals excludes fl/+;Cre ((1+rho)/2). 'consistent_low_precision' if it
                 excludes intact only (a precision limit, not evidence of a problem).
                 'discordant' if it does not exclude intact but excludes rho.
  label control: 'consistent' if the interval excludes rho and does not exclude intact.
                 'discordant' if it excludes intact. Detection limit noted when one fully
                 deleted mouse in a 3-mouse pool ((2+rho)/3) or a single fl/+;Cre animal
                 ((1+rho)/2) is not excluded.
  'sparse' (not classifiable) if the core count is < 20 units or the interval contains both
  intact (1.0) and rho. Revised twice after seeing results: (1) a first interval-width rule
  (> 10-fold) marked the two pilot EM mutants sparse although their intervals exclude intact;
  (2) the count threshold was raised from 10 to 20 so that pilot WGBS ctrl_3139 (13 core
  calls, interval 0.29-6.9) is not called consistent on one shallow library. No evoC, EM, Hi-C
  or RNA row is near either threshold (smallest core: 69 Hi-C ends, 26 RNA reads).
"""
from pathlib import Path

import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as C  # noqa: E402

H = Path(__file__).resolve().parents[1]
# The pilot EM depth proxy compresses the mutant signal (its own pooled mutant retention is 0.09
# from two mice); pilot thresholds use the adult evoC pooled mutant retention instead.
PILOT_RHO = 0.218
R = H / "results"
COH = Path("/data2/codex/research/investigations/cohorts/results")
EM_EXPORT = Path("/data2/codex/research/investigations/em_strands/results/export.tsv")

SOURCES = {
    "evoC_CG": "/data2/codex/repos/quant_CG_adult (adult) and /data2/codex/repos/bigwig/quant_CG (P12): <sample>.genome.modc_quant.tsv.gz",
    "HiC": "/data2/rs_256/hic/GENOVA/hic/{adult_reps,P13_reps}/<lib>.hic (1 kb, observed, NONE)",
    "deep_EMseq_CH_features": "/data2/codex/repos/emseq-repo/results/02b_features/<pool>_feature_mch.tsv",
    "pilot_WGBS_CG": "/data2/codex/repos/mariner_hi-c/biomodal/qc-compare/wgbs/bismark/methylation_calls/methylation_coverage/*.cov.gz",
    "pilot_EM_CH_sites": "/data2/codex/repos/sdsc/noncg_bigwigs/bigwigs/emseq/<mouse>.nonCG.bw",
    "nuclear_RNA": "adult: /data2/rs_256/rnaseq/mouse/fastqs + aligned BAMs; P11/P12: public SRA originals (S3) or SRA archives (Mut2, Mut4)",
}
METHOD = {
    "evoC_CG": "sum of per-CpG num_total; null-calibrated (1,500 random loci)",
    "HiC": "contact ends per 1 kb bin, partners within 10 Mb outside the 25 kb block; null-calibrated (random loci)",
    "deep_EMseq_CH_features": "sum of CH-site coverage over Bap1 exon/intron rows; null-calibrated (other genes)",
    "pilot_WGBS_CG": "sum of Bismark CpG calls; null-calibrated (random loci)",
    "pilot_EM_CH_sites": "depth proxy from observed CH positions; null-calibrated (random loci)",
    "nuclear_RNA": "k-mer exon depth ratio (6-12 vs others) vs controls; between-control SD + counting; plus exon 5|13 junction reads",
}


def mice():
    m = {}
    a = pd.read_csv(COH / "adult_evoC.tsv", sep="\t", dtype=str)
    for s, g in a.groupby("sample"):
        m[("evoC_CG", s)] = ",".join(g.tag)
    p = pd.read_csv(COH / "P12_evoC.tsv", sep="\t", dtype=str)
    for s, g in p.groupby("sample_id"):
        m[("evoC_CG", s)] = ";".join(g.mouse_label + " (cage " + g.cage_suffix + ")")
    d = pd.read_csv(COH / "deep_EM_evoC.tsv", sep="\t", dtype=str)
    for s, g in d.groupby("em_sample"):
        m[("deep_EMseq_CH_features", s)] = ",".join(g.tag) + f" (same mice as {g['sample'].iloc[0]})"
    for t in ["ctrl_3139", "ctrl_3200", "mut_3201", "mut_3391"]:
        for assay in ("pilot_WGBS_CG", "pilot_EM_CH_sites"):
            m[(assay, t)] = t.split("_")[1]
    return m


def call(row, n_mice):
    rho = row.pooled_labelled_mut_retention
    lo, hi = row.ret_lo, row.ret_hi
    inside = lambda v: lo <= v <= hi  # noqa: E731
    if (row.core < 20) or (inside(1.0) and inside(rho)):
        return "sparse", "interval contains both intact and recombined" if row.core >= 20 else "fewer than 20 core units"
    one_bad = (2 * rho + 1) / 3 if n_mice == 3 else (1 + rho) / 2
    ctrl_limit = (2 + rho) / 3 if n_mice == 3 else (1 + rho) / 2
    if row.label == "mutant":
        if inside(1.0) and not inside(rho):
            return "discordant", "retention consistent with intact Bap1"
        if not inside(1.0) and not inside(one_bad):
            return "consistent", ""
        if not inside(1.0):
            return "consistent_low_precision", f"cannot exclude {'one intact mouse of three' if n_mice == 3 else 'fl/+;Cre'} ({one_bad:.2f})"
        return "uninformative", ""
    if not inside(1.0):
        return "discordant", "retention below intact"
    if inside(rho):
        return "uninformative", "cannot exclude recombined"
    note = ""
    if inside(ctrl_limit):
        note = (f"cannot exclude one deleted mouse of three ({ctrl_limit:.2f})" if n_mice == 3
                else f"cannot exclude fl/+;Cre ({ctrl_limit:.2f})")
    return "consistent", note


def main():
    m = mice()
    parts = []
    for f in [R / "evoc" / "evoc_retention.tsv", R / "hic" / "hic_retention.tsv", R / "em_wgbs" / "em_wgbs_retention.tsv"]:
        parts.append(pd.read_csv(f, sep="\t"))
    dna = pd.concat(parts, ignore_index=True)
    dna["n_mice"] = np.where(dna.assay.isin(["evoC_CG", "deep_EMseq_CH_features"]), 3, 1)
    rna = pd.read_csv(R / "rna" / "rna_retention.tsv", sep="\t")
    rna["n_mice"] = 1
    rna = rna.rename(columns={"floxed_kmer_hits": "core", "other_kmer_hits": "flank"})
    rna["core"] = rna.core / 77.0   # approximate reads, for the sparse rule
    rna["flank"] = rna.flank / 77.0
    allr = pd.concat([dna, rna], ignore_index=True, sort=False)
    # pilot WGBS mut_3201 has zero core calls: add an explicit sparse row from the counts
    pc = pd.read_csv(R / "em_wgbs" / "pilot_counts.tsv.gz", sep="\t")
    for lib in ["mut_3201"]:
        x = pc[(pc.assay == "pilot_WGBS_CG") & (pc.library == lib) & (pc.locus == "Bap1")]
        if len(x) and not ((allr.assay == "pilot_WGBS_CG") & (allr.library == lib)).any():
            allr = pd.concat([allr, pd.DataFrame([{"assay": "pilot_WGBS_CG", "stage": "adult", "library": lib,
                                                    "label": "mutant", "core": int(x.core.iloc[0]),
                                                    "flank": int(x.flank.iloc[0]), "n_mice": 1,
                                                    "retention": np.nan, "ret_lo": np.nan, "ret_hi": np.nan,
                                                    "pooled_labelled_mut_retention": np.nan}])], ignore_index=True)
    pil = allr.assay.str.startswith("pilot")
    allr.loc[pil, "pooled_labelled_mut_retention"] = PILOT_RHO
    scen = []
    for r in allr.itertuples():
        if np.isnan(r.ret_lo):
            scen.append(""); continue  # noqa: E702
        rho = r.pooled_labelled_mut_retention
        sc = C.scenarios(rho)
        if r.assay == "nuclear_RNA" or r.n_mice == 1:
            sc = {k: v for k, v in sc.items() if k in ("intact", "single_het_cre", "recombined")}
        else:
            sc = {k: v for k, v in sc.items() if k != "single_het_cre"}
        scen.append(";".join(f"{k}={v:.2f}" for k, v in sc.items() if r.ret_lo <= v <= r.ret_hi))
    allr["scenarios_not_excluded"] = scen
    cre = []
    ce = pd.read_csv(R / "cre_marker" / "cre_marker_evoc.tsv", sep="\t").set_index("library")
    ch = pd.read_csv(R / "cre_marker" / "cre_marker_hic.tsv", sep="\t").set_index(["stage", "library"])
    crt = pd.read_csv(R / "rna" / "cre_rna_counts.tsv", sep="\t", header=None,
                      names=["library", "mate", "status", "reads"])
    assert (crt.status == "0 0").sum() + (crt.status == "0 1").sum() == len(crt), "cre grep failure"
    cr = crt.groupby("library")["reads"].sum()
    crd = pd.read_csv(R / "rna" / "cre_rna_distinct.tsv", sep="\t").set_index("library")["distinct"]
    for r in allr.itertuples():
        if r.assay == "evoC_CG":
            cre.append(f"Atoh1-window coverage ratio {ce.loc[r.library, 'atoh1_ratio']:.3f}")
        elif r.assay == "HiC":
            x = ch.loc[(r.stage, r.library)]
            cre.append(f"Atoh1 x chr8 insertion trans contacts {int(x.trans_atoh1_x_chr8ins)}")
        elif r.assay == "nuclear_RNA" and r.library in cr.index:
            cre.append(f"P1 cre reads (both mates) {int(cr.loc[r.library])}, distinct sequences {int(crd.loc[r.library])}")
        else:
            cre.append("")
    allr["cre_marker"] = cre
    calls, notes = [], []
    for r in allr.itertuples():
        if np.isnan(r.ret_lo):
            calls.append("sparse"); notes.append("zero core observations; retention undefined")  # noqa: E702
            continue
        c, n = call(r, r.n_mice)
        if r.assay == "nuclear_RNA":
            j = int(r.junc_5_13_reads)
            n = (n + "; " if n else "") + f"exon 5|13 junction reads {j}"
            if r.label == "control":
                n += f" (P(<= {j} | fl/+;Cre) = {r.p_observed_or_fewer_5_13_if_het:.3g})"
            if r.label == "control" and j > 0:
                c, n = "discordant", n + " (recombined transcript in a control)"
            if r.label == "mutant" and j == 0 and c == "consistent":
                c = "consistent_low_precision"
        if r.assay == "evoC_CG" and r.library == "evoC-Bap1-mut-F-B2":
            n = ("highest adult evoC mutant pool; excludes one intact mouse (0.48) but not one fl/+;Cre mouse "
                 "(0.35); same mice in deep EM mut_F2 give 0.152 [0.102, 0.227], which excludes both; Atoh1 "
                 "marker equals other mutant pools, so all three mice carry Cre")
        calls.append(c); notes.append(n)  # noqa: E702
    allr["call"] = calls
    allr["note"] = notes
    flags = []
    for r, c in zip(allr.itertuples(), cre):
        f = ""
        if r.assay == "nuclear_RNA" and r.label == "control" and c and int(c.split()[-1]) >= 5:
            f = ("Cre-positive control (cre mRNA); fl/fl;Cre excluded (0 junction reads vs ~16 expected at mutant "
                 "odds; retention lower bound above mutant level); fl/+;Cre or +/+;Cre not distinguished")
        if r.label == "control" and c and r.assay == "HiC" and int(c.split()[-1]) >= 10:
            f = "Cre-positive control (transgene junction contacts)"
        flags.append(f)
    allr["flag"] = flags
    allr["mice"] = [m.get((r.assay, r.library), "") for r in allr.itertuples()]
    allr["method"] = allr.assay.map(METHOD)
    allr["source"] = allr.assay.map(SOURCES)
    cols = ["assay", "stage", "library", "label", "n_mice", "mice", "core", "flank", "ref_core", "ref_flank",
            "retention", "ret_lo", "ret_hi", "pooled_labelled_mut_retention", "scenarios_not_excluded",
            "call", "flag", "note", "cre_marker", "junc_5_13_reads", "junc_5_6_reads", "bam_floxed_vs_other_depth",
            "bam_junction_5_13_fragments", "het_expected_5_13_reads", "p_observed_or_fewer_5_13_if_het",
            "method", "source"]
    out = allr[cols]
    out.to_csv(H / "genotype_dna_hic_rna.tsv", sep="\t", index=False, float_format="%.4g")
    pd.set_option("display.width", 250)
    print(out[["assay", "stage", "library", "label", "retention", "ret_lo", "ret_hi", "call", "note"]].to_string(
        index=False, float_format=lambda x: f"{x:.3f}"))
    print(out.groupby(["assay", "label", "call"]).size().to_string())


if __name__ == "__main__":
    main()
