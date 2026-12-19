# research/reviews/opus_audit/crossmark_diffbind/code/lab_tables.py
# Describe the lab's cross-mark DiffBind result tables and match their rows to the
# candidate control peak BEDs. Read-only on lab files. Writes to ../results and stdout.
import sys
from pathlib import Path
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parents[1] / "results"
DPA = Path("/data2/rs_256/workdir/DPA")
TABLES = {
    "K27me3_inK27ac": DPA / "in_K27ac/K27me3_inK27ac_Bap1_adult/K27me3_inK27ac_Bap1_adult_diffbind_results.txt",
    "ATAC_inK27ac": DPA / "in_K27ac/ATAC_inK27ac_Bap1/ATAC_inK27ac_Bap1_diffbind_results.txt",
    "K27ac_inK27ac": DPA / "in_K27ac/K27ac_inK27ac_Bap1_adult/K27ac_inK27ac_Bap1_adult_diffbind_results.txt",
    "K27ac_inK27me3": DPA / "in_K27me3/K27ac_inK27me3_Bap1_adult/K27ac_inK27me3_Bap1_adult_diffbind_results.txt",
    "ATAC_inK27me3": DPA / "in_K27me3/ATAC_inK27me3_Bap1/ATAC_inK27me3_Bap1_diffbind_results.txt",
    "K27me3_inK27me3": DPA / "in_K27me3/K27me3_inK27me3_Bap1_adult/K27me3_inK27me3_Bap1_adult_diffbind_results.txt",
}
BEDS = {
    "inK27ac": DPA / "consensus_peaksets/220310index25H3K27acLatePeakRegions_subtracted.bed",
    "inK27me3": DPA / "consensus_peaksets/220310index29H3K27me3LatePeakRegions_subtracted.bed",
}


def merge_bed(bed: pd.DataFrame, gap: int) -> pd.DataFrame:
    """Merge intervals (0-based half-open) that overlap or lie within `gap` bp."""
    rows = []
    for ch, g in bed.sort_values(["chrom", "start"]).groupby("chrom", sort=False):
        s, e = None, None
        for a, b in zip(g.start.values, g.end.values):
            if s is None:
                s, e = a, b
            elif a <= e + gap:
                e = max(e, b)
            else:
                rows.append((ch, s, e)); s, e = a, b
        rows.append((ch, s, e))
    return pd.DataFrame(rows, columns=["chrom", "start", "end"])


def main():
    summary = []
    beds = {}
    for k, p in BEDS.items():
        b = pd.read_csv(p, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
        beds[k] = b
        print(f"{k}: BED rows {len(b)}; chroms {b.chrom.nunique()}")
    for name, path in TABLES.items():
        t = pd.read_csv(path, sep="\t")
        n = len(t)
        sig = t.FDR < 0.05
        up = int((sig & (t.Fold > 0)).sum()); down = int((sig & (t.Fold < 0)).sum())
        # Fold sign versus Conc_mut - Conc_ctrl
        dconc = t.Conc_mut - t.Conc_ctrl
        agree = int((np.sign(dconc) == np.sign(t.Fold)).sum())
        # match to BED
        key = "inK27ac" if name.endswith("inK27ac") else "inK27me3"
        b = beds[key]
        bset = set(zip(b.chrom, b.start + 1, b.end))  # DiffBind reports 1-based closed
        bset0 = set(zip(b.chrom, b.start, b.end))
        tk = list(zip(t.seqnames, t.start, t.end))
        exact1 = sum(x in bset for x in tk)
        exact0 = sum(x in bset0 for x in tk)
        width_check = int((t.width == t.end - t.start + 1).sum())
        chroms = sorted(t.seqnames.unique(), key=str)
        summary.append(dict(table=name, rows=n, up_FDR05=up, down_FDR05=down,
                            up_over_down=round(up / max(down, 1), 3),
                            fold_sign_agrees_conc=agree, exact_bed_match_start_plus1=exact1,
                            exact_bed_match_start0=exact0, width_eq_end_minus_start_plus1=width_check,
                            n_chrom=len(chroms), has_chrX="chrX" in chroms,
                            median_width=float(t.width.median()), max_width=int(t.width.max()),
                            min_width=int(t.width.min()),
                            frac_up_all=round(float((t.Fold > 0).mean()), 4),
                            median_fold=round(float(t.Fold.median()), 4)))
        print(name, summary[-1])
    # Merged-BED row counts
    for k, b in beds.items():
        for gap in (0, 1):
            m = merge_bed(b, gap)
            print(f"{k}: merged gap={gap} rows {len(m)}; minus non-canonical {int((~m.chrom.str.contains('_|chrM')).sum())}")
    pd.DataFrame(summary).to_csv(OUT / "lab_tables_summary.tsv", sep="\t", index=False)


if __name__ == "__main__":
    sys.exit(main())
