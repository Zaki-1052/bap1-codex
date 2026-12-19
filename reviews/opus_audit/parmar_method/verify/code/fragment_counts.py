# research/reviews/opus_audit/parmar_method/verify/code/fragment_counts.py
# Independent raw-fragment depth scale for the parmar_method verification.
# For each of the 12 adult H2AK119ub public libraries (fragment parquet files made by Astra from
# the public FASTQs): keep MAPQ>=30 fragments on chr1-19, collapse exact duplicates on
# (chrom, left, span), count fragment midpoints falling in each autosomal region [start, end).
# Writes per-region counts and per-library totals (N unique autosomal fragments; also total
# per-library MAPQ>=30 fragments before collapsing). This scale does not use the lab's tracks,
# the percentile factors, lab_trace's 50 bp sums, or the unit's code.
# Usage: python -I fragment_counts.py <out_dir>
import sys, time
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow.parquet as pq

FRAG = Path("/data2/codex/work/retained/fragments")
LIBS = {  # public_metadata.tsv public_name -> run_accession (H2AK119ubLate*)
    "Ctrl1": "SRR37101575", "Ctrl2": "SRR37101574", "Ctrl3": "SRR37101573", "Ctrl4": "SRR37101572",
    "Ctrl5": "SRR37101570", "Ctrl6": "SRR37101569", "Mut1": "SRR37101568", "Mut2": "SRR37101567",
    "Mut3": "SRR37101566", "Mut4": "SRR37101565", "Mut5": "SRR37101564", "Mut6": "SRR37101563"}
BEDS = {
    "me3late": "/data2/rs_256/hic/cool/mariner_hi-c/peaks/old/other/220310index29H3K27me3LatePeakRegions.bed",
    "pcgenes": "/data/rs_256/genomewide_plots/UCSC-protein_coding_genes.bed",
}


def log(m):
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), m, flush=True)


def main():
    out = Path(sys.argv[1])
    meta = pd.read_csv("/data2/codex/research/investigations/fragments/results/public_metadata.tsv", sep="\t")
    for lib, srr in LIBS.items():  # fail loudly on any mapping mismatch
        name = meta.loc[meta.run_accession == srr, "public_name"].item()
        if name != f"H2AK119ubLate{lib}":
            raise SystemExit(f"mapping mismatch {lib} {srr} {name}")
    beds = {k: pd.read_csv(p, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"]) for k, p in BEDS.items()}
    counts = {k: np.zeros((len(b), 12), dtype=np.int64) for k, b in beds.items()}
    tot = []
    for j, (lib, srr) in enumerate(LIBS.items()):
        t = pq.read_table(FRAG / f"{srr}.parquet", columns=["ch", "left", "span", "mapq"]).to_pandas()
        if j == 0:
            log(f"ch codes present: {sorted(t.ch.unique().tolist())}")
        n_q30_all = int((t.mapq >= 30).sum())
        t = t[(t.mapq >= 30) & (t.ch >= 1) & (t.ch <= 19)]
        n_q30_auto = len(t)
        t = t.drop_duplicates(["ch", "left", "span"])
        n_u = len(t)
        mid = t.left.values.astype(np.int64) + t.span.values.astype(np.int64) // 2
        ch = t.ch.values
        for k, b in beds.items():
            for c in range(1, 20):
                sel = np.flatnonzero(b.chrom.values == f"chr{c}")
                if len(sel) == 0:
                    continue
                m = np.sort(mid[ch == c])
                counts[k][sel, j] = np.searchsorted(m, b.end.values[sel], "left") - np.searchsorted(m, b.start.values[sel], "left")
        tot.append(dict(lib=lib, srr=srr, n_q30_all_chrom=n_q30_all, n_q30_chr1_19=n_q30_auto, n_unique_q30_chr1_19=n_u))
        log(f"{lib} {srr}: q30 all {n_q30_all}, q30 chr1-19 {n_q30_auto}, unique {n_u}")
    pd.DataFrame(tot).to_csv(out / "fragment_totals.tsv", sep="\t", index=False)
    for k, b in beds.items():
        df = b.copy()
        for j, lib in enumerate(LIBS):
            df[lib] = counts[k][:, j]
        df = df[df.chrom.isin([f"chr{c}" for c in range(1, 20)])]
        df.to_csv(out / f"{k}_fragment_counts.tsv.gz", sep="\t", index=False, compression="gzip")
        log(f"wrote {k}: {len(df)} autosomal rows")


if __name__ == "__main__":
    main()
