# research/reviews/opus_audit/settle_ctrl3/bap1_floxed_coverage.py
"""Genomic test of Bap1 recombination in every CUT&RUN library with a fragment parquet.

CUT&RUN fragments are genomic DNA. In cells where Math1-Cre has recombined the floxed Bap1
allele, the DNA between the loxP sites (introns 5 and 12; exons 6-12 of ENSMUST00000022458)
is gone. A library from a mutant cerebellum should therefore have fewer fragments in the
exon 6-12 core relative to the Bap1 flanks than a control library of the same mark.

Question: does H2AK119ubLateCtrl3 (2024-07-25), which carries Cre transgene reads at mutant
levels, show recombined Bap1 (mutant-like ratio) or intact Bap1 (control-like ratio)?

Counts fragments (MAPQ>=30) by midpoint. Core = exon 6 start to exon 12 end, the part that
is certainly deleted whatever the exact loxP positions in introns 5 and 12. Flanks = 10 kb
on each side outside the gene's exons 5 and 13 boundaries. Readable bases in each window
come from the lab's hard-masked mm10, which is the reference the fragments were aligned to.
"""
import glob
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import pyarrow.compute as pc

OUT = Path(__file__).resolve().parent
LAB_FASTA = Path("/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa")
META = Path("/data2/codex/research/investigations/fragments/results/public_metadata.tsv")
CHROM, CH_CODE = "chr14", 14
# GENCODE vM25 ENSMUST00000022458 exons (1-based inclusive): exon 5 31253456-31253575,
# exon 6 starts 31254033, exon 12 ends 31256791, exon 13 31257289-31257767.
CORE = (31254033 - 1, 31256791)            # 0-based half-open
FLANK_L = (31253400 - 10000, 31253400)       # upstream of exon 5 end region
FLANK_R = (31257400, 31257400 + 10000)       # downstream of exon 13 start
WINDOWS = {"core": [CORE], "flank": [FLANK_L, FLANK_R]}

DIRS = {
    "public_adult_and_p12": "/data2/codex/work/retained/fragments",
    "lab_bam_p12_ring1b": "/data2/codex/work/retained/opus/fragments",
    "adult_me3": "/data2/codex/work/retained/opus/fragments_me3_adult",
}


def readable_bases():
    """Non-N bases of each window in the lab's hard-masked reference."""
    fai = pd.read_csv(str(LAB_FASTA) + ".fai", sep="\t", header=None, index_col=0)
    length, offset, linebases, linewidth = fai.loc[CHROM, [1, 2, 3, 4]].astype(int)
    out = {}
    with open(LAB_FASTA, "rb") as fh:
        for name, ivs in WINDOWS.items():
            n = 0
            for s, e in ivs:
                # read the lines covering [s, e)
                first = offset + (s // linebases) * linewidth + s % linebases
                last = offset + ((e - 1) // linebases) * linewidth + (e - 1) % linebases
                fh.seek(first)
                raw = fh.read(last - first + 1).replace(b"\n", b"")
                assert len(raw) == e - s, (name, len(raw), e - s)
                n += sum(1 for b in raw if b not in b"Nn")
            out[name] = n
    return out


def count(path):
    t = pq.read_table(path, columns=["ch", "left", "span", "mapq"],
                      filters=[("ch", "=", CH_CODE)])
    left = t.column("left").to_numpy().astype(np.int64)
    mid = left + t.column("span").to_numpy().astype(np.int64) // 2
    mq = t.column("mapq").to_numpy()
    keep = mq >= 30
    mid = mid[keep]
    res = {}
    for name, ivs in WINDOWS.items():
        res[name] = int(sum(((mid >= s) & (mid < e)).sum() for s, e in ivs))
    res["chr14_total"] = int(keep.sum())
    return res


def main():
    meta = pd.read_csv(META, sep="\t", dtype=str).set_index("run_accession")
    rows = []
    for src, d in DIRS.items():
        for p in sorted(glob.glob(f"{d}/*.parquet")):
            stem = Path(p).stem
            name = meta.loc[stem, "public_name"] if stem in meta.index else stem
            date = meta.loc[stem, "collection_date"] if stem in meta.index else ""
            sex = meta.loc[stem, "sex"] if stem in meta.index else ""
            c = count(p)
            rows.append({"source": src, "file": stem, "library": name, "date": date, "sex": sex, **c})
    df = pd.DataFrame(rows)
    lname = df["library"].str.lower()
    df["genotype"] = np.where(lname.str.contains("mut"), "mut",
                              np.where(lname.str.contains("ctrl"), "ctrl", "?"))
    rb = readable_bases()
    df["readable_core_bp"] = rb["core"]
    df["readable_flank_bp"] = rb["flank"]
    # density ratio: core fragments per readable kb over flank fragments per readable kb
    df["core_per_flank_density"] = (df["core"] / rb["core"]) / (df["flank"] / rb["flank"])
    df = df.sort_values(["library"])
    df.to_csv(OUT / "bap1_floxed_coverage.tsv", sep="\t", index=False)
    pd.set_option("display.width", 200)
    print(f"readable bp: {rb}")
    print(df[["library", "date", "sex", "genotype", "core", "flank", "core_per_flank_density"]].to_string(index=False))
    # mark-level summary
    df["mark"] = df["library"].str.replace(r"(Early|Late)?(Ctrl|Mut|ctrl|mut).*$", "", regex=True)
    g = df.groupby(["mark", "genotype"])["core_per_flank_density"].agg(["count", "median", "min", "max"])
    print(g.to_string())


if __name__ == "__main__":
    sys.exit(main())
