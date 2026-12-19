# research/reviews/opus_audit/snp_blocks/code/impact.py
"""Consequences of the genotype-associated non-B6 interval for downstream genotype contrasts.

1. Interval: 1 Mb windows with permutation family-wise p < 0.05 for carrier status vs genotype
   (window_genotype_tests.tsv.gz). Core = windows where >= 80% of mutant animals and <= 2 control animals
   carry a non-B6 haplotype (>= 10 measured animals per genotype); core_span = first to last core window
   (used for genes and RNA; labelled "core" in output file names). Defined after seeing the tests.
2. Genes (GENCODE vM25 gene BED) in the core and full interval.
3. Adult nuclear RNA (Astra's salmon sex/age-adjusted DESeq2 table) and P12 RNA (early-modality release):
   share of tested genes with padj < 0.05 inside vs outside the interval (Fisher), with the genes listed.
   A cis-acting difference between the non-B6 haplotype and B6 would appear as excess DE genes here.
4. Adult H2AK119ub DiffBind full peaks (up / down / invariant): counts per Mb inside vs outside.
5. Per-assay library-level mutant-minus-control dosage imbalance (cohort_dose_differences.tsv.gz):
   windows with |difference| >= 0.5 merged into runs.
Usage: python impact.py <results_dir>
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

GENES = "/data2/codex/repos/emseq-repo/data/gencode.vM25.mouse.genes.annotation.bed"
RNA_ADULT = "/data2/codex/research/investigations/rna/tables/salmon_adult_adjusted_genes.tsv"
RNA_P12 = "/data2/codex/research/investigations/rna/tables/p12_early_modality_genes.tsv"
UB = {k: f"/data2/codex/repos/early-modality/data/PI/adult/K119ub_fullpeak_{k}.bed" for k in ["up", "down", "invariant"]}
MM10_AUTO_MB = 2_475  # autosomal mm10 length in Mb (approx., for per-Mb rates only)


def runs(df, key):
    out = []
    for (a, c), g in df.groupby([key, "chrom"]):
        mbs = sorted(g.mb)
        s = p = mbs[0]
        for m in mbs[1:] + [None]:
            if m is not None and m == p + 1:
                p = m
                continue
            out.append(dict(group=a, chrom=c, start_mb=s, end_mb=p + 1, n_windows=p + 1 - s))
            if m is not None:
                s = p = m
    return pd.DataFrame(out)


def in_interval(chrom, start, end, ints):
    mid = (start + end) / 2 / 1e6
    hit = np.zeros(len(chrom), bool)
    for r in ints.itertuples():
        hit |= (chrom == r.chrom) & (mid >= r.start_mb) & (mid < r.end_mb)
    return hit


def de_test(df, ints, label, R, rows):
    t = df[df.padj.notna()].copy()
    t["inside"] = in_interval(t.chrom.to_numpy(), t.start.to_numpy(), t.end.to_numpy(), ints)
    t["sig"] = t.padj < 0.05
    a = int((t.inside & t.sig).sum()); b = int((t.inside & ~t.sig).sum())
    c = int((~t.inside & t.sig).sum()); d = int((~t.inside & ~t.sig).sum())
    orr, p = fisher_exact([[a, b], [c, d]])
    rows.append(dict(dataset=label, tested_inside=a + b, sig_inside=a, tested_outside=c + d, sig_outside=c,
                     frac_sig_inside=a / max(a + b, 1), frac_sig_outside=c / max(c + d, 1), odds_ratio=orr, p_fisher=p,
                     sig_inside_down=int((t.inside & t.sig & (t.log2FoldChange < 0)).sum()),
                     sig_inside_up=int((t.inside & t.sig & (t.log2FoldChange > 0)).sum())))
    t[t.inside & t.sig].sort_values("padj")[["gene_symbol", "chrom", "start", "end", "baseMean", "log2FoldChange", "padj"]].to_csv(
        R / f"de_genes_in_interval_{label}.tsv", sep="\t", index=False, float_format="%.4g")


def main(R):
    R = Path(R)
    T = pd.read_csv(R / "window_genotype_tests.tsv.gz", sep="\t")
    sig = T[T.p_carrier_fwer_perm < 0.05].assign(group="fwer05")
    core = T[(T.mut_carriers >= 0.8 * T.n_mut) & (T.ctrl_carriers <= 2) & (T.n_mut >= 10) & (T.n_ctrl >= 10)].assign(group="core")
    cr = runs(core, "group")
    # the haplotype is physically contiguous: core_span runs from the first to the last core window on the
    # chromosome, including site-poor windows in between that cannot be measured
    span = pd.DataFrame([dict(group="core_span", chrom=c, start_mb=int(g.start_mb.min()), end_mb=int(g.end_mb.max()),
                              n_windows=int(g.end_mb.max() - g.start_mb.min())) for c, g in cr.groupby("chrom")])
    ints = pd.concat([runs(sig, "group"), cr, span])
    ints.to_csv(R / "genotype_associated_intervals.tsv", sep="\t", index=False)
    print(ints.to_string())
    full = ints[ints.group == "fwer05"]
    cor = ints[ints.group == "core_span"]
    G = pd.read_csv(GENES, sep="\t")
    G["chrom"] = "chr" + G.Chromosome.astype(str)
    G = G.drop_duplicates("Name")
    for lab, I in [("full", full), ("core", cor)]:
        g = G[in_interval(G.chrom.to_numpy(), G.Start.to_numpy(), G.End.to_numpy(), I)]
        g[["chrom", "Start", "End", "Name"]].to_csv(R / f"genes_in_interval_{lab}.tsv", sep="\t", index=False)
        print(lab, "protein-coding-annotation genes:", len(g))
    rows = []
    A = pd.read_csv(RNA_ADULT, sep="\t")
    A = A[A.in_model.astype(str).str.upper() == "TRUE"]
    for lab, I in [("full", full), ("core", cor)]:
        de_test(A, I, f"adult_{lab}", R, rows)
    P = pd.read_csv(RNA_P12, sep="\t")
    coords = A[["gene_symbol", "chrom", "start", "end"]].drop_duplicates("gene_symbol")
    full_coords = pd.read_csv(RNA_ADULT, sep="\t")[["gene_symbol", "chrom", "start", "end"]].drop_duplicates("gene_symbol")
    P = P.merge(full_coords, on="gene_symbol", how="inner")
    for lab, I in [("full", full), ("core", cor)]:
        de_test(P, I, f"p12_{lab}", R, rows)
    D = pd.DataFrame(rows)
    D.to_csv(R / "rna_de_enrichment_in_interval.tsv", sep="\t", index=False, float_format="%.4g")
    print(D.to_string())
    prow = []
    for k, f in UB.items():
        b = pd.read_csv(f, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
        b = b[b.chrom.str.match(r"^chr\d+$")]
        for lab, I in [("full", full), ("core", cor)]:
            ins = in_interval(b.chrom.to_numpy(), b.start.to_numpy(), b.end.to_numpy(), I)
            mb_in = float(I.n_windows.sum())
            prow.append(dict(peaks=k, interval=lab, n_inside=int(ins.sum()), per_mb_inside=ins.sum() / mb_in,
                             n_outside=int((~ins).sum()), per_mb_outside=(~ins).sum() / (MM10_AUTO_MB - mb_in)))
    Pk = pd.DataFrame(prow)
    Pk.to_csv(R / "ub_diffbind_peaks_in_interval.tsv", sep="\t", index=False, float_format="%.4g")
    print(Pk.to_string())
    C = pd.read_csv(R / "cohort_dose_differences.tsv.gz", sep="\t")
    C = C[C.chrom != "chrX"]
    big = C[(C.dose_diff.abs() >= 0.5) & (C.n_mut >= 2) & (C.n_ctrl >= 2)].copy()
    big["group"] = big.assay + "|" + np.where(big.dose_diff > 0, "mut_more", "ctrl_more")
    Rn = runs(big, "group")
    Rn = Rn.sort_values(["group", "chrom", "start_mb"])
    Rn.to_csv(R / "cohort_imbalance_runs.tsv", sep="\t", index=False)
    print(Rn[Rn.n_windows >= 3].to_string())


if __name__ == "__main__":
    main(*sys.argv[1:])
