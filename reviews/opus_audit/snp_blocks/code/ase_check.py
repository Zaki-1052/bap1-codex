# research/reviews/opus_audit/snp_blocks/code/ase_check.py
"""Is RNA differential expression inside the Cre-linked chr8 interval a cis effect of the non-B6 haplotype?

Two discriminating checks for genes in the core interval (genotype_associated_intervals.tsv, group core,
merged to one span):
1. Allelic balance. Donor-allele sites = union SNP sites inside the span where pooled DNA from carrier
   mutant libraries (ATACmut2-6, Ring1Bmut1-4; ATACmut1 excluded as a mixture) has >= 10 reads and alt
   fraction >= 0.25. In carrier mutant RNA libraries (heterozygous), pooled RNA alt fraction per gene at
   those sites is compared with the DNA alt fraction at the same sites and with the span-wide RNA alt
   fraction (binomial test). A Bap1 effect in trans lowers both alleles alike (balance unchanged); a cis
   difference (expression or read mapping) shifts the RNA alt fraction away from the DNA expectation.
2. Carrier controls. Per-sample normalized expression (Astra's salmon sex/age-adjusted DESeq2 counts) of
   the adult DE genes in the core (de_genes_in_interval_adult_core.tsv) in controls that carry the
   haplotype versus controls that do not, and mutants. The only carrier control is RNAseqLateCtrl6, the
   Cre-positive control (same animal as H2AK119ubLateCtrl3), so Cre and haplotype are confounded there.
Usage: python ase_check.py <sites.npz> <counts_dir> <results_dir> [start_mb end_mb]
Optional start/end (Mb) replace the core span, e.g. 44 69 to include the site-poor, genotype-unmeasured
windows 44-48 that lie between associated windows; outputs then carry the suffix _<start>_<end>.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import binomtest

RNA = "/data2/codex/research/investigations/rna/tables/salmon_adult_adjusted_genes.tsv"
NORM = "/data2/codex/research/investigations/rna/tables/salmon_adult_adjusted_normalized_counts.tsv"
META = "/data2/codex/research/investigations/fragments/results/public_metadata.tsv"
DNA_CARRIERS = ["ATACmut2", "ATACmut3", "ATACmut4", "ATACmut5", "ATACmut6", "Ring1Bmut1", "Ring1Bmut2", "Ring1Bmut3", "Ring1Bmut4"]


def main(sites, cdir, R, smb=None, emb=None):
    R = Path(R)
    suf = "" if smb is None else f"_{smb}_{emb}"
    S = np.load(sites)
    I = pd.read_csv(R / "genotype_associated_intervals.tsv", sep="\t")
    core = I[I.group == "core_span"]
    chrom, lo, hi = "chr8", int(core.start_mb.min()) * 1_000_000, int(core.end_mb.max()) * 1_000_000
    if smb is not None:
        lo, hi = int(smb) * 1_000_000, int(emb) * 1_000_000
    ci = list(S["chrom"]).index(chrom)
    insite = (S["ci"] == ci) & (S["pos0"] >= lo) & (S["pos0"] < hi) & ~S["refsus"]
    idx_span = np.flatnonzero(insite)
    pos = S["pos0"][idx_span]

    def counts(lib):
        d = np.load(Path(cdir) / f"{lib}.npz")
        a = np.zeros(len(S["pos0"]), np.int64)
        r = np.zeros(len(S["pos0"]), np.int64)
        a[d["idx"]] = d["alt"]
        r[d["idx"]] = d["ref"]
        return a[idx_span], r[idx_span]
    da = np.zeros(len(idx_span), np.int64)
    dr = np.zeros(len(idx_span), np.int64)
    for l in DNA_CARRIERS:
        a, r = counts(l)
        da += a
        dr += r
    dn = da + dr
    donor = (dn >= 10) & (da / np.maximum(dn, 1) >= 0.25)
    W = pd.read_csv(R / "windows.tsv.gz", sep="\t")
    w = W[(W.chrom == chrom) & (W.mb >= lo // 1_000_000) & (W.mb < hi // 1_000_000) & W.lib.str.startswith("RNAseqLate")]
    carrier = w.groupby("lib").dose.mean()
    rna_libs = sorted(carrier.index)
    mut_car = [l for l in rna_libs if "Mut" in l and carrier[l] >= 0.5]
    ctl_car = [l for l in rna_libs if "Ctrl" in l and carrier[l] >= 0.5]
    print("span", chrom, lo, hi, "sites", len(idx_span), "donor-alt sites", int(donor.sum()),
          "DNA alt frac at donor sites", round(da[donor].sum() / dn[donor].sum(), 3))
    print("carrier RNA mutants", mut_car, "carrier RNA controls", ctl_car)
    ra = np.zeros(len(idx_span), np.int64)
    rr = np.zeros(len(idx_span), np.int64)
    for l in mut_car:
        a, r = counts(l)
        ra += a
        rr += r
    G = pd.read_csv(RNA, sep="\t")
    G = G[(G.chrom == chrom) & (G.end > lo) & (G.start < hi) & (G.in_model.astype(str).str.upper() == "TRUE")]
    span_a = ra[donor].sum()
    span_n = (ra + rr)[donor].sum()
    p0 = span_a / span_n
    rows = []
    for g in G.itertuples():
        m = donor & (pos >= g.start - 1) & (pos < g.end)
        n_r = int((ra + rr)[m].sum())
        if n_r < 20:
            continue
        a_r = int(ra[m].sum())
        n_d = int(dn[m].sum())
        rows.append(dict(gene=g.gene_symbol, start=g.start, end=g.end, baseMean=g.baseMean, log2FC=g.log2FoldChange,
                         padj=g.padj, donor_sites=int(m.sum()), rna_reads=n_r, rna_alt_frac=a_r / n_r,
                         dna_alt_frac=da[m].sum() / max(n_d, 1), p_vs_span=binomtest(a_r, n_r, p0).pvalue))
    T = pd.DataFrame(rows).sort_values("padj")
    T["span_rna_alt_frac"] = p0
    T.to_csv(R / f"ase_chr8_core{suf}.tsv", sep="\t", index=False, float_format="%.4g")
    pd.set_option("display.width", 250)
    print("span-wide RNA alt fraction in carrier mutants:", round(p0, 3), "reads", int(span_n))
    print(T.to_string())
    # carrier controls versus non-carrier controls, per sample normalized counts
    M = pd.read_csv(META, sep="\t").set_index("public_name").run_accession
    N = pd.read_csv(NORM, sep="\t").set_index("gene_id")
    gid = pd.read_csv(RNA, sep="\t").set_index("gene_symbol").gene_id
    # all adult DE genes (padj < 0.05) whose span lies in the core interval (impact.py output)
    de = pd.read_csv(R / "de_genes_in_interval_adult_core.tsv", sep="\t").gene_symbol.tolist()
    ctl_all = [l for l in rna_libs if "Ctrl" in l]
    mut_all = [l for l in rna_libs if "Mut" in l]
    out = []
    for g in de:
        x = N.loc[gid[g]] if not isinstance(gid[g], pd.Series) else N.loc[gid[g].iloc[0]]
        v = {l: float(x[M[l]]) for l in rna_libs}
        nc = [v[l] for l in ctl_all if l not in ctl_car]
        out.append(dict(gene=g, mean_noncarrier_ctrl=np.mean(nc), carrier_ctrl=";".join(f"{l}:{v[l]:.1f}" for l in ctl_car),
                        carrier_ctrl_over_noncarrier_log2=np.log2(np.mean([v[l] for l in ctl_car]) / np.mean(nc)) if ctl_car else np.nan,
                        mut_over_noncarrier_ctrl_log2=np.log2(np.mean([v[l] for l in mut_all]) / np.mean(nc)),
                        noncarrier_ctrl_range=f"{min(nc):.1f}-{max(nc):.1f}"))
    O = pd.DataFrame(out)
    O.to_csv(R / f"carrier_control_expression_chr8{suf}.tsv", sep="\t", index=False, float_format="%.4g")
    print(O.to_string())


if __name__ == "__main__":
    main(*sys.argv[1:])
