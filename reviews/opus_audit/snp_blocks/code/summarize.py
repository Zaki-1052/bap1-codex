# research/reviews/opus_audit/snp_blocks/code/summarize.py
"""Tables and figures for the strain-background audit.

1. Genome-wide dosage heatmap (libraries x 1 Mb windows), grouped by cohort and genotype.
2. Focus table: dosage per library at chr8 30-43 Mb (lab 'Math1cre_haplotype_block'), the chr8 window
   holding the lab's Math1-Cre insertion site (49.66-49.835 Mb), chr8 64-72 Mb and the Bap1 window
   (chr14:31 Mb), with Cre read counts where available.
3. Comparison with the red-team mismatch-rate blocks (same subsampled BAMs).
4. Gene families (Hox, Vmn1r/Vmn2r/Olfr/Skint/Mup/Esp/Scgb clusters) against non-B6 frequency and the
   genotype tests.
5. Per-Mb mutant-minus-control non-B6 dosage among the 12 H2AK119ub libraries against the red-team's
   reproduction of the pooled 1 Mb quiet-chromatin H2AK119ub map.
Usage: python summarize.py <results_dir> <figures_dir>
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from scipy.stats import spearmanr

GENES = "/data2/codex/repos/emseq-repo/data/gencode.vM25.mouse.genes.annotation.bed"
RT_BLOCKS = "/data2/codex/research/reviews/opus_redteam/results/haplotype_blocks_by_library.tsv"
RT_MAP = "/data2/codex/research/reviews/opus_redteam/results/claim3_mb_table.tsv.gz"
CRE = "/data2/codex/research/investigations/ub_composition/spike/results/expansion/vector_local_mates.tsv"
CHROMS = [f"chr{i}" for i in range(1, 20)] + ["chrX"]
ORDER = ["H2AK119ub", "H3K27ac", "H3K27me3", "H3K27me1", "ATAC", "RING1B", "RNA", "DevWT_H2AK119ub"]


def dose_table(R):
    W = pd.read_csv(R / "windows.tsv.gz", sep="\t")
    W.loc[W.shared_site_reads < 10, "dose"] = np.nan  # as animals.py MIN_SHARED
    return W


def heatmap(W, L, F):
    L = L.copy()
    L["o1"] = L.assay.map({a: i for i, a in enumerate(ORDER)})
    L = L.sort_values(["o1", "genotype", "collection_date", "lib"])
    libs = [l for l in L.lib if l in set(W.lib)]
    chrom_len = W.groupby("chrom").mb.max() + 1
    offs, x = {}, 0
    for c in CHROMS:
        offs[c] = x
        x += int(chrom_len.get(c, 0))
    M = np.full((len(libs), x), np.nan)
    li = {l: i for i, l in enumerate(libs)}
    for r in W.itertuples():
        if r.chrom in offs and r.lib in li:
            M[li[r.lib], offs[r.chrom] + r.mb] = r.dose
    cmap = ListedColormap(["#e6e6e6", "#519ced", "#0e3d7e"])
    cmap.set_bad("#ffffff")
    fig, ax = plt.subplots(figsize=(16, 0.16 * len(libs) + 2))
    ax.imshow(np.ma.masked_invalid(M), aspect="auto", interpolation="nearest", cmap=cmap, vmin=0, vmax=2)
    for c in CHROMS:
        ax.axvline(offs[c] - 0.5, color="#666666", lw=0.4)
    ax.set_xticks([offs[c] + chrom_len.get(c, 0) / 2 for c in CHROMS])
    ax.set_xticklabels([c.replace("chr", "") for c in CHROMS], fontsize=7)
    lab = [f"{l}  ({L.set_index('lib').loc[l, 'genotype']})" for l in libs]
    ax.set_yticks(range(len(libs)))
    ax.set_yticklabels(lab, fontsize=6)
    ax.axvline(offs["chr8"] + 49.7, color="#d0021b", lw=0.8, ls=":")
    ax.axvline(offs["chr14"] + 31.25, color="#d0021b", lw=0.8, ls=":")
    ax.set_xlabel("chromosome (1 Mb windows); dotted red: Math1-Cre insertion (chr8:49.7 Mb) and Bap1 (chr14:31.25 Mb)", fontsize=8)
    ax.set_title("Non-C57BL/6 dosage per library: light gray B6, mid blue heterozygous, dark blue homozygous, white <10 reads at shared non-B6 sites", fontsize=9)
    fig.tight_layout()
    fig.savefig(F / "dosage_heatmap.png", dpi=200)
    fig.savefig(F / "dosage_heatmap.pdf")
    plt.close(fig)


def focus(W, L, R):
    cre = pd.read_csv(CRE, sep="\t")
    cre = cre[(cre.element == "P1_cre") & (cre["filter"] == "aligned50")].drop(columns=["element", "filter"]).T[0]
    regs = {"chr8_30_43": ("chr8", 30, 43), "chr8_49_creins": ("chr8", 49, 50), "chr8_64_72": ("chr8", 64, 72),
            "chr14_31_bap1": ("chr14", 31, 32), "chr14_26_36": ("chr14", 26, 36)}
    rows = []
    for l in L.itertuples():
        d = W[W.lib == l.lib]
        row = dict(lib=l.lib, assay=l.assay, genotype=l.genotype, date=l.collection_date, sex=l.sex,
                   cre_pairs_spike=cre.get(l.lib, np.nan))
        for k, (c, a, b) in regs.items():
            x = d[(d.chrom == c) & (d.mb >= a) & (d.mb < b)]
            row[f"{k}_mean_dose"] = x.dose.mean()
            row[f"{k}_hom_windows"] = int((x.dose == 2).sum())
            row[f"{k}_windows"] = int(x.dose.notna().sum())
        rows.append(row)
    Fo = pd.DataFrame(rows)
    Fo.to_csv(R / "focus_chr8_chr14.tsv", sep="\t", index=False, float_format="%.3g")
    return Fo


def redteam(W, R):
    B = pd.read_csv(RT_BLOCKS, sep="\t")
    rows = []
    for b in B.itertuples():
        d = W[(W.lib == b.lib) & (W.chrom == b.chrom) & (W.mb >= b.start_mb) & (W.mb < b.end_mb)]
        rows.append(dict(lib=b.lib, chrom=b.chrom, start_mb=b.start_mb, end_mb=b.end_mb, rt_median_oe=b.median_oe,
                         windows_scored=int(d.dose.notna().sum()), frac_nonB6=float((d.dose > 0).mean()) if d.dose.notna().any() else np.nan,
                         mean_dose=d.dose.mean()))
    C = pd.DataFrame(rows)
    C.to_csv(R / "redteam_block_comparison.tsv", sep="\t", index=False, float_format="%.3g")
    # reverse: our blocks in red-team libraries that the red team did not list
    return C


def families(W, L, R):
    G = pd.read_csv(GENES, sep="\t")
    G["chrom"] = "chr" + G.Chromosome.astype(str)
    fam = {"Hox": r"^Hox[abcd]\d", "Vmn1r": r"^Vmn1r", "Vmn2r": r"^Vmn2r", "Olfr": r"^Olfr", "Skint": r"^Skint",
           "Mup": r"^Mup\d", "Esp": r"^Esp\d", "Scgb": r"^Scgb"}
    T = pd.read_csv(R / "window_genotype_tests.tsv.gz", sep="\t")
    D = W.pivot_table(index=["chrom", "mb"], columns="lib", values="dose", aggfunc="first")
    sub = [l for l in L[L.assay.isin(ORDER[:-1])].lib if l in D.columns]
    nonb6 = (D[sub] > 0).sum(1) / D[sub].notna().sum(1)
    rows = []
    for f, pat in fam.items():
        g = G[G.Name.str.contains(pat, regex=True)].drop_duplicates("Name")
        g = g.assign(mb=(g.Start // 1_000_000).astype(int))
        for (c, mb), gg in g.groupby(["chrom", "mb"]):
            if len(gg) < (1 if f == "Hox" else 3):
                continue
            t = T[(T.chrom == c) & (T.mb == mb)]
            rows.append(dict(family=f, chrom=c, mb=mb, n_genes=len(gg), frac_colony_libs_nonB6=nonb6.get((c, mb), np.nan),
                             libs_scored=int(D.loc[(c, mb), sub].notna().sum()) if (c, mb) in D.index else 0,
                             p_carrier=t.p_carrier.iloc[0] if len(t) else np.nan,
                             mut_carriers=t.mut_carriers.iloc[0] if len(t) else np.nan, n_mut=t.n_mut.iloc[0] if len(t) else np.nan,
                             ctrl_carriers=t.ctrl_carriers.iloc[0] if len(t) else np.nan, n_ctrl=t.n_ctrl.iloc[0] if len(t) else np.nan))
    Fm = pd.DataFrame(rows)
    Fm.to_csv(R / "gene_family_windows.tsv", sep="\t", index=False, float_format="%.3g")
    return Fm


def map_check(W, L, R):
    M = pd.read_csv(RT_MAP, sep="\t")[["chrom", "mb", "ub"]]
    ub = L[L.assay == "H2AK119ub"]
    D = W[W.lib.isin(ub.lib)].pivot_table(index=["chrom", "mb"], columns="lib", values="dose", aggfunc="first")
    mut = [l for l in ub[ub.genotype == "mut"].lib if l in D.columns]
    ctl = [l for l in ub[ub.genotype == "ctrl"].lib if l in D.columns]
    diff = (D[mut].mean(1) - D[ctl].mean(1)).rename("dose_mut_minus_ctrl").reset_index()
    J = M.merge(diff, on=["chrom", "mb"]).dropna()
    rho = spearmanr(J.ub, J.dose_mut_minus_ctrl)
    big = J[J.dose_mut_minus_ctrl.abs() >= 0.5]
    out = pd.DataFrame([dict(n_mb=len(J), spearman_rho=rho.statistic, p=rho.pvalue, n_mb_absdiff_ge_half=len(big),
                             mean_map_where_mut_more=big[big.dose_mut_minus_ctrl > 0].ub.mean(),
                             mean_map_where_ctrl_more=big[big.dose_mut_minus_ctrl < 0].ub.mean(),
                             sd_map_all=J.ub.std())])
    out.to_csv(R / "ub_map_vs_dosage.tsv", sep="\t", index=False, float_format="%.4g")
    return out


def main(R, F):
    R, F = Path(R), Path(F)
    F.mkdir(exist_ok=True)
    L = pd.read_csv(R / "libraries.tsv", sep="\t")
    W = dose_table(R)
    heatmap(W, L, F)
    pd.set_option("display.width", 250)
    print(focus(W, L, R).to_string())
    C = redteam(W, R)
    print("red-team blocks:", len(C), "scored:", int((C.windows_scored > 0).sum()),
          "with >=50% of scored windows non-B6:", int((C.frac_nonB6 >= 0.5).sum()))
    print(C.groupby(pd.cut(C.rt_median_oe, [0, 5, 10, 20, 1000])).frac_nonB6.describe().to_string())
    print(families(W, L, R).to_string())
    print(map_check(W, L, R).to_string())


if __name__ == "__main__":
    main(*sys.argv[1:])
