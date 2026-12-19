# research/reviews/opus_audit/align_filters/code/call_diagnostics.py
"""Diagnostics behind README numbers that were first computed inline (saved here and rerun).

1. MeCP2 exact-lab matrix: replace the S48mut1 Q15 column with DiffBind's own count of the
   unfiltered S48 BAM (diffbind_mapq_default.R, minQC 15) and its library size (7,146,834), giving
   dbrep/mecp2s48lab_counts_Q15LAB.tsv.gz and _libsizes.tsv for deseq_emulate.R.
   With --after-deseq: compare the resulting calls with the lab table site by site.
2. Calls inside chr8:30-43 Mb (the Math1-Cre haplotype block) per run and setting.
3. P12: calls gained or lost at Q0 against Q15, their removed-read fractions and chromosomes.
4. Opus's earlier lab-BAM parquets keep about half the pairs (read 1 leftmost only).
Usage: python call_diagnostics.py [--after-deseq]
"""
import sys

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

S = "/data2/codex/work/scratch/opus_audit/align_filters"
D = f"{S}/dbrep"
MECP2 = "/data2/rs_256/workdir/DPA/MeCP2/260806_MeCP2_adult_filtered_final/260806_MeCP2_adult_filtered_final"
S48_LIBSIZE = 7146834   # countBam(mapqFilter=15)$records / 2 on the unfiltered BAM (logs/diffbind_mapq_default.log)


def s48_matrix():
    c = pd.read_csv(f"{D}/mecp2_adult_counts_Q15.tsv.gz", sep="\t")
    r = pd.read_csv(f"{S}/mapq_default_S48.tsv", sep="\t")
    if len(r) != len(c) or not (c.site.to_numpy() == np.arange(len(c))).all():
        raise SystemExit("site order mismatch")
    changed = int((r.q15.to_numpy() != c.S48mut1.to_numpy()).sum())
    c["S48mut1"] = r.q15.astype(int).to_numpy()
    c.to_csv(f"{D}/mecp2s48lab_counts_Q15LAB.tsv.gz", sep="\t", index=False)
    lsz = pd.read_csv(f"{D}/mecp2_adult_libsizes.tsv", sep="\t")
    lsz = lsz[lsz.setting == "Q15"].copy()
    lsz["setting"] = "Q15LAB"
    lsz.loc[lsz.column == "S48mut1", "libsize_reads_div2"] = S48_LIBSIZE
    lsz.to_csv(f"{D}/mecp2s48lab_libsizes.tsv", sep="\t", index=False)
    print(f"[1] S48mut1 column replaced by DiffBind's count at {changed} of {len(c)} sites; library size {S48_LIBSIZE}")


def s48_compare():
    nc = pd.read_csv(MECP2 + "_normalized_counts.csv")
    lab = pd.read_csv(MECP2 + "_diffbind_results.txt", sep="\t")
    s = pd.DataFrame({"site": np.arange(len(nc)), "seqnames": nc.seqnames, "start": nc.start, "end": nc.end})
    m = s.merge(lab, on=["seqnames", "start", "end"], how="left")
    d = pd.read_csv(f"{D}/mecp2s48lab_deseq_Q15LAB.tsv.gz", sep="\t").set_index("site").reindex(m.site)
    lc = np.where(m.FDR < 0.05, np.sign(m.Fold), 0)
    ec = np.where(d.padj.to_numpy() < 0.05, np.sign(d.log2FC.to_numpy()), 0)
    print(f"[1] exact-lab emulation vs lab table, by site: lab calls {int((lc != 0).sum())}, emulated {int((ec != 0).sum())}, "
          f"identical call (incl. sign) at {int((lc == ec).sum())}/{len(lc)} sites; "
          f"max |log10 padj diff| {np.nanmax(np.abs(np.log10(np.clip(m.FDR.to_numpy(), 1e-300, 1)) - np.log10(np.clip(d.padj.to_numpy(), 1e-300, 1)))):.2e}; "
          f"Spearman(lab Fold, emulated log2FC) {pd.Series(m.Fold.to_numpy()).corr(pd.Series(d.log2FC.to_numpy()), method='spearman'):.4f}")


def chr8_block():
    for run in ["mecp2_adult", "ring1b_3rep", "p12ub_250823"]:
        m = pd.read_csv(f"{D}/{run}_labels.tsv", sep="\t")
        blk = ((m.chrom == "chr8") & (m.start >= 30_000_000) & (m.end <= 43_000_000)).to_numpy()
        out = [f"[2] {run}: sites in chr8:30-43Mb {int(blk.sum())}/{len(m)}; lab calls there {int(((m.call != 'ns').to_numpy() & blk).sum())} "
               f"(up {int(((m.call == 'up').to_numpy() & blk).sum())}) of {int((m.call != 'ns').sum())}"]
        for st in ["Q0", "Q15", "Q30", "Q15D"]:
            d = pd.read_csv(f"{D}/{run}_deseq_{st}.tsv.gz", sep="\t").set_index("site").reindex(m.site)
            c = (d.padj < 0.05).to_numpy()
            out.append(f"{st} {int((c & blk).sum())} (up {int((c & blk & (d.log2FC.to_numpy() > 0)).sum())})")
        print("; ".join(out))


def p12_gained():
    P = f"{D}/p12ub_250823"
    m = pd.read_csv(f"{P}_labels.tsv", sep="\t").set_index("site")
    d0 = pd.read_csv(f"{P}_deseq_Q0.tsv.gz", sep="\t").set_index("site")
    d15 = pd.read_csv(f"{P}_deseq_Q15.tsv.gz", sep="\t").set_index("site").reindex(d0.index)
    c0 = pd.read_csv(f"{P}_counts_Q0.tsv.gz", sep="\t").set_index("site")
    c10 = pd.read_csv(f"{P}_counts_Q10.tsv.gz", sep="\t").set_index("site")
    ctrl = [c for c in c0.columns if c.startswith("ctrl")]
    mut = [c for c in c0.columns if c.startswith("mut")]
    sets = {"gained at Q0": d0.index[(d0.padj < 0.05) & (d15.padj >= 0.05)],
            "lost at Q0": d0.index[(d0.padj >= 0.05) & (d15.padj < 0.05)],
            "all Q15 calls": d15.index[d15.padj < 0.05]}
    for name, idx in sets.items():
        fc = 1 - c10.loc[idx, ctrl].sum(1) / c0.loc[idx, ctrl].sum(1)
        fm = 1 - c10.loc[idx, mut].sum(1) / c0.loc[idx, mut].sum(1)
        g = m.loc[idx]
        print(f"[3] P12 {name}: n={len(idx)}, up {int((d0.loc[idx].log2FC > 0).sum())}; median frac MAPQ<10 ctrl {fc.median():.3f} mut {fm.median():.3f}; "
              f"in chr8:30-43Mb {int(((g.chrom == 'chr8') & (g.start >= 30e6) & (g.end <= 43e6)).sum())}; top chromosomes {g.chrom.value_counts().head(5).to_dict()}")


def opus_half():
    a = pq.ParquetFile("/data2/codex/work/retained/opus/fragments/H2AK119ubEarlyCtrl1.parquet").metadata.num_rows
    b = pq.ParquetFile(f"{S}/frags/P12ub_ctrl1.parquet").metadata.num_rows
    print(f"[4] opus/fragments/H2AK119ubEarlyCtrl1.parquet rows {a} vs proper pairs {b} in the same BAM: {a / b:.3f}")


if __name__ == "__main__":
    if "--after-deseq" in sys.argv:
        s48_compare()
        chr8_block()
        p12_gained()
        opus_half()
    else:
        s48_matrix()
