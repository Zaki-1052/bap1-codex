# research/reviews/opus_audit/snp_blocks/code/make_libraries.py
"""Library manifest for the strain-background audit: BAM path, assay, genotype label, depth class,
reference used for alignment, and public collection metadata (date, birth date, sex) where available.

Depth classes:
  subsampled  4M-pair FASTQ subsample re-aligned by Opus's spike pipeline to full UCSC mm10 (unsorted);
              the only base-level adult H2AK119ub / H3K27ac / H3K27me3 / H3K27me1 reads on EC2.
  full        the lab's original full-depth BAM (hard-masked mm10 Bowtie 2, or STAR on the same FASTA).
Usage: python make_libraries.py <out.tsv>
"""
import sys
from pathlib import Path
import pandas as pd

META = "/data2/codex/research/investigations/fragments/results/public_metadata.tsv"
SUB = Path("/data2/codex/work/scratch/opus/spike/bam")
ATAC = "/data/rs_256/atac_workdir/aligned.aug10/251126_ATAC_adult{mt}/sorted_ATAC{g}{i}_aligned_reads.bam"
RING = "/data2/codex/research/investigations/polycomb/results/bam_sources.tsv"
RNA = "/data2/rs_256/rnaseq/mouse/aligned/RNAseqLate{g}{i}_Aligned.sortedByCoord.out.bam"
DEV = "/data/rs_256/workdir/aligned.aug10/H2AK119ub_dev/sorted_H2AK119ub_ctrl_{i}_late_aligned_reads.bam"


def main(out):
    rows = []
    for b in sorted(SUB.glob("*.mouse_sub.bam")):
        lib = b.name.replace(".mouse_sub.bam", "")
        assay = lib.split("Late")[0]
        g = "ctrl" if "Ctrl" in lib else "mut"
        rows.append(dict(lib=lib, assay=assay, genotype=g, depth="subsampled", sorted=False, reference="full_mm10", bam=str(b)))
    for g, mt in [("ctrl", ""), ("mut", "_mutant")]:
        for i in range(1, 7):
            lib = f"ATAC{g}{i}"
            rows.append(dict(lib=lib, assay="ATAC", genotype=g, depth="full", sorted=True, reference="lab_masked_mm10",
                             bam=ATAC.format(mt=mt, g=g, i=i)))
    R = pd.read_csv(RING, sep="\t")
    R = R[R["mark"] == "ring"]
    for r in R.itertuples():
        rows.append(dict(lib=r.sample, assay="RING1B", genotype=r.condition, depth="full", sorted=True,
                         reference="lab_masked_mm10", bam=r.bam))
    for g in ["Ctrl", "Mut"]:
        for i in range(1, 8):
            lib = f"RNAseqLate{g}{i}"
            rows.append(dict(lib=lib, assay="RNA", genotype=g.lower(), depth="full", sorted=True,
                             reference="lab_masked_mm10", bam=RNA.format(g=g, i=i)))
    for i in range(1, 5):
        rows.append(dict(lib=f"DevWT_H2AK119ub_late{i}", assay="DevWT_H2AK119ub", genotype="wt_development",
                         depth="full", sorted=True, reference="lab_masked_mm10", bam=DEV.format(i=i)))
    L = pd.DataFrame(rows)
    M = pd.read_csv(META, sep="\t")[["public_name", "run_accession", "age", "collection_date", "birth_date", "sex"]]
    L = L.merge(M.rename(columns={"public_name": "lib"}), on="lib", how="left")
    missing = [b for b in L.bam if not Path(b).exists()]
    if missing:
        raise FileNotFoundError(missing)
    L["bam_bytes"] = [Path(b).stat().st_size for b in L.bam]
    L.to_csv(out, sep="\t", index=False)
    print(L.groupby(["assay", "genotype", "depth"]).size().to_string())


if __name__ == "__main__":
    main(sys.argv[1])
