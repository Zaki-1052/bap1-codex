# research/reviews/opus_audit/snp_blocks/code/atacmut1_checks.py
"""ATACmut1 composition indicators and the sensitivity of Astra's per-library ATAC contrasts to it.

1. Cre-linked haplotype level: per chr8 sub-interval (49-52, 54-58, 58-62, 64-69 Mb), pooled shared-site
   alt fraction in ATACmut1 divided by the pooled value in the carrier ATAC mutants (ATACmut2-6).
2. Cre reads per million autosomal reads (flox_cre_atac.tsv, sex_idxstats.tsv): ATACmut1 / median of
   ATACmut2-6.
3. Share of library windows (autosomal, >= 300 shared-site reads) with intermediate alt fraction
   (0.03-0.25) for every full-depth library.
4. Astra's per-library ATAC values (investigations/fragments/results/ATAC_ratios.tsv.gz): for every
   numerator/denominator/method/metric, mutant-minus-control difference of means with all 6 v 6 and
   without ATACmut1 (5 v 6), and where ATACmut1 sits between the control mean (0) and the mean of the
   other mutants (1).
Usage: python atacmut1_checks.py <results_dir>
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

RATIOS = "/data2/codex/research/investigations/fragments/results/ATAC_ratios.tsv.gz"


def main(R):
    R = Path(R)
    W = pd.read_csv(R / "windows.tsv.gz", sep="\t")
    W = W[W.chrom != "chrX"]
    W["a"] = W.shared_site_alt_frac * W.shared_site_reads
    out = []
    others = [f"ATACmut{i}" for i in range(2, 7)]
    for a, b in [(49, 52), (54, 58), (58, 62), (64, 69)]:
        x = W[(W.chrom == "chr8") & (W.mb >= a) & (W.mb < b)]
        m1 = x[x.lib == "ATACmut1"]
        mo = x[x.lib.isin(others)]
        f1 = m1.a.sum() / m1.shared_site_reads.sum()
        fo = mo.a.sum() / mo.shared_site_reads.sum()
        out.append(dict(indicator=f"chr8:{a}-{b} haplotype alt frac (mut1 / mut2-6)", mut1=f1, others=fo, ratio=f1 / fo,
                        mut1_reads=m1.shared_site_reads.sum()))
    F = pd.read_csv(R / "flox_cre_atac.tsv", sep="\t")
    c = F.set_index("lib").cre_per_million_autosomal
    out.append(dict(indicator="Cre reads per M autosomal (mut1 / median mut2-6)", mut1=c["ATACmut1"],
                    others=c[others].median(), ratio=c["ATACmut1"] / c[others].median(), mut1_reads=np.nan))
    O = pd.DataFrame(out)
    x = W[W.shared_site_reads >= 300]
    inter = x.groupby("lib").apply(lambda d: pd.Series(dict(windows=len(d), intermediate=int(((d.shared_site_alt_frac >= 0.03) & (d.shared_site_alt_frac < 0.25)).sum()))), include_groups=False)
    inter["frac"] = inter.intermediate / inter.windows
    inter = inter[~inter.index.str.startswith("H3K27") & ~inter.index.str.startswith("H2AK119ubLate")]
    inter.to_csv(R / "intermediate_fraction_by_library.tsv", sep="\t", float_format="%.4g")
    A = pd.read_csv(RATIOS, sep="\t")
    rows = []
    for k, g in A.groupby(["numerator", "denominator", "method", "metric"]):
        v = g.set_index("sample").value
        ctl = v[[s for s in v.index if s.startswith("ATACctrl")]]
        mut = v[[s for s in v.index if s.startswith("ATACmut")]]
        if len(ctl) != 6 or len(mut) != 6:
            continue
        mo = mut.drop("ATACmut1")
        d_all = mut.mean() - ctl.mean()
        d_wo = mo.mean() - ctl.mean()
        pos = (mut["ATACmut1"] - ctl.mean()) / (mo.mean() - ctl.mean()) if mo.mean() != ctl.mean() else np.nan
        rows.append(dict(numerator=k[0], denominator=k[1], method=k[2], metric=k[3], delta_6v6=d_all, delta_5v6=d_wo,
                         change_pct=100 * (d_wo - d_all) / d_all if d_all != 0 else np.nan,
                         mut1_position_ctrl0_mut1=pos, sd_ctrl=ctl.std(), sd_mut_wo=mo.std()))
        # library-quality comparator: ATACctrl1 (same collection date, similar chrY/autosome profile) placed on
        # the same scale with the other five controls as zero
        c5 = ctl.drop("ATACctrl1")
        pos_c1 = (ctl["ATACctrl1"] - c5.mean()) / (mo.mean() - c5.mean()) if mo.mean() != c5.mean() else np.nan
        rows[-1]["ctrl1_position_ctrl0_mut1"] = pos_c1
    S = pd.DataFrame(rows)
    S.to_csv(R / "atacmut1_sensitivity.tsv", sep="\t", index=False, float_format="%.4g")
    big = S[S.delta_5v6.abs() > 2 * S.sd_ctrl / np.sqrt(6)]
    q = lambda x: f"median {x.median():.3f} IQR {x.quantile(0.25):.3f} to {x.quantile(0.75):.3f} (range {x.min():.2f} to {x.max():.2f})"
    summ = [f"contrasts total {len(S)}; with |delta_5v6| > 2 x SD_ctrl/sqrt(6): {len(big)}",
            f"ATACmut1 position (0 = control mean, 1 = mean of ATACmut2-6): {q(big.mut1_position_ctrl0_mut1)}",
            f"ATACctrl1 position (0 = mean of ATACctrl2-6, 1 = mean of ATACmut2-6): {q(big.ctrl1_position_ctrl0_mut1)}",
            f"change of delta without ATACmut1 (%): {q(big.change_pct)}"]
    F2 = pd.read_csv(R / "flox_cre_atac.tsv", sep="\t").set_index("lib")
    cu = F2.cre_per_million_unmapped
    summ.append(f"Cre per M unmapped: ATACmut1 {cu['ATACmut1']:.2f} vs median ATACmut2-6 {cu[others].median():.2f} (ratio {cu['ATACmut1'] / cu[others].median():.3f})")
    (R / "atacmut1_summary.txt").write_text("\n".join(summ) + "\n")
    print("\n".join(summ))
    O.to_csv(R / "atacmut1_indicators.tsv", sep="\t", index=False, float_format="%.4g")
    pd.set_option("display.width", 250)
    print(O.to_string())
    print(inter.sort_values("frac").to_string())
    print(S.to_string())


if __name__ == "__main__":
    main(*sys.argv[1:])
