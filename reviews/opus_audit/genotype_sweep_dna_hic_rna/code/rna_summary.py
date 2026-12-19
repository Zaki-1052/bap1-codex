# research/reviews/opus_audit/genotype_sweep_dna_hic_rna/code/rna_summary.py
"""Per-library Bap1 recombination calls for nuclear RNA (adult 7 v 7, P11/P12 5 v 5).

Inputs: rna_kmer_per_library.tsv (classify_rna_hits.py, all 24 libraries, k-mer method) and
results/rna_bam_adult/bap1_deletion_per_library.tsv (Astra's bap1_exon_junctions.py rerun
unchanged on the 14 adult STAR BAMs).

Exon retention = library (floxed exons 6-12 depth / other exons depth) divided by the mean of
that ratio in the other labelled controls of the same stage. RNA abundance per exon varies
between animals, so the interval uses the observed between-control spread: SD of log ratio
among controls of the stage (leave-one-out not applied to the SD), plus a counting term
1/n_floxed_reads + 1/n_other_reads (reads approximated as k-mer hits / 77, the number of
25-mers in a 101-base read). Recombination-specific evidence: reads carrying the exon 5|13
junction (never expected without Cre recombination) and their share of reads leaving exon 5.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import poisson

KM_PER_READ = 101 - 25 + 1
DNA_RHO = {"adult": 0.218, "p12": 0.274}   # pooled labelled-mutant evoC retention (evoc_retention.tsv)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--kmer", required=True, type=Path)
    p.add_argument("--bam", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    a = p.parse_args()
    k = pd.read_csv(a.kmer, sep="\t")
    b = pd.read_csv(a.bam, sep="\t").rename(columns={"sample": "library"})
    k["log_ratio"] = np.log(k.floxed_vs_other_depth)
    rows = []
    for stage, g in k.groupby("stage"):
        ctrl = g[g.condition == "ctrl"]
        mut = g[g.condition == "mut"]
        sd = float(ctrl.log_ratio.std(ddof=1))
        rho_mut = float(np.exp(mut.log_ratio.mean() - ctrl.log_ratio.mean()))
        # Junction test for a fl/+;Cre animal labelled control. In mutants the odds of
        # 5|13 over 5|6 reads is O_m = k*r/(1-r), with r the recombined fraction of alleles and
        # k the relative stability of the recombined transcript. r is taken from the same-stage
        # evoC DNA pools (1 - pooled mutant retention: adult 0.218, P12 0.274; an assumption
        # across cohorts). A heterozygote has r/2 of alleles recombined: O_h = k*(r/2)/(1-r/2).
        o_m = mut.junc_5_13_reads.sum() / mut.junc_5_6_reads.sum()
        r = 1 - (DNA_RHO["adult"] if stage == "adult" else DNA_RHO["p12"])
        kk = o_m * (1 - r) / r
        o_h = kk * (r / 2) / (1 - r / 2)
        print(f"{stage}: mutant 5|13:5|6 odds {o_m:.2f}; DNA r {r:.3f}; implied k {kk:.2f}; het odds {o_h:.2f}")
        for r in g.itertuples():
            ref = ctrl[ctrl.library != r.library]
            ret = float(np.exp(r.log_ratio - ref.log_ratio.mean()))
            n_f, n_o = r.floxed_kmer_hits / KM_PER_READ, r.other_kmer_hits / KM_PER_READ
            se = float(np.sqrt(sd ** 2 + 1 / n_f + 1 / n_o + sd ** 2 / len(ref)))
            sc = {"intact": 1.0, "single_het_cre": (1 + rho_mut) / 2, "recombined": rho_mut}
            keep = [s for s, v in sc.items() if abs(np.log(ret / v)) <= 1.96 * se]
            row = {"assay": "nuclear_RNA", "stage": "adult" if stage == "adult" else "P11_P12",
                   "library": r.library, "label": "control" if r.condition == "ctrl" else "mutant",
                   "floxed_kmer_hits": r.floxed_kmer_hits, "other_kmer_hits": r.other_kmer_hits,
                   "floxed_vs_other_depth": r.floxed_vs_other_depth,
                   "retention": ret, "ret_lo": ret * np.exp(-1.96 * se), "ret_hi": ret * np.exp(1.96 * se),
                   "se_log": se, "control_log_sd": sd, "pooled_labelled_mut_retention": rho_mut,
                   "junc_5_13_reads": r.junc_5_13_reads, "junc_5_6_reads": r.junc_5_6_reads,
                   "junc_12_13_reads": r.junc_12_13_reads,
                   "frac_5_13_of_exon5_out": r.frac_5_13_of_exon5_out,
                   "het_expected_5_13_reads": o_h * r.junc_5_6_reads,
                   "p_observed_or_fewer_5_13_if_het": float(poisson.cdf(r.junc_5_13_reads, o_h * r.junc_5_6_reads)),
                   "scenarios_not_excluded": ";".join(keep)}
            if r.library in set(b.library):
                bb = b.set_index("library").loc[r.library]
                row.update({"bam_floxed_vs_other_depth": bb.floxed_vs_other_depth,
                            "bam_junction_5_13_fragments": bb.junction_5_to_13_distinct_BAM_fragments})
            rows.append(row)
    out = pd.DataFrame(rows)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(a.out, sep="\t", index=False, float_format="%.4g")
    pd.set_option("display.width", 250)
    print(out[["stage", "library", "label", "floxed_vs_other_depth", "bam_floxed_vs_other_depth", "retention",
               "ret_lo", "ret_hi", "junc_5_13_reads", "junc_5_6_reads", "bam_junction_5_13_fragments",
               "het_expected_5_13_reads", "p_observed_or_fewer_5_13_if_het",
               "scenarios_not_excluded"]].to_string(index=False, float_format=lambda x: f"{x:.3f}"))
    for stage, g in out.groupby("stage"):
        c, m = g[g.label == "control"], g[g.label == "mutant"]
        print(f"{stage}: control ratio mean {c.floxed_vs_other_depth.mean():.3f} "
              f"(range {c.floxed_vs_other_depth.min():.3f}-{c.floxed_vs_other_depth.max():.3f}); mutant mean "
              f"{m.floxed_vs_other_depth.mean():.3f} ({m.floxed_vs_other_depth.min():.3f}-{m.floxed_vs_other_depth.max():.3f}); "
              f"5|13 junction reads controls {int(c.junc_5_13_reads.sum())}, mutants {int(m.junc_5_13_reads.sum())} "
              f"(per-library {m.junc_5_13_reads.min()}-{m.junc_5_13_reads.max()})")


if __name__ == "__main__":
    main()
