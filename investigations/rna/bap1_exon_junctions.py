#!/usr/bin/env python
# research/investigations/rna/bap1_exon_junctions.py
"""Check adult exon 6–12 deletion evidence using locally aligned RNA-seq."""
import argparse
import csv
import re
from pathlib import Path
import numpy as np
import pysam

p = argparse.ArgumentParser()
p.add_argument("rna_data", type=Path)
p.add_argument("out", type=Path)
a = p.parse_args()
tx = "ENSMUST00000022458.10"  # GENCODE vM10 principal protein-coding Bap1 transcript.
exons = {}
for line in (a.rna_data / "gencode.vM10.annotation.gtf").open():
    if f'transcript_id "{tx}"' not in line:
        continue
    f = line.rstrip("\n").split("\t")
    if f[2] != "exon":
        continue
    n = int(re.search(r"exon_number (\d+);", f[-1]).group(1))
    exons[n] = (f[0], int(f[3]) - 1, int(f[4]))
assert sorted(exons) == list(range(1, 18))
assert all(e[0] == "chr14" for e in exons.values())

def junction(donor, acceptor):
    return (exons[donor][2], exons[acceptor][1])  # 0-based half-open intron.

juncs = {(5, 6): junction(5, 6), (12, 13): junction(12, 13),
         (5, 13): junction(5, 13), (4, 5): junction(4, 5),
         (13, 14): junction(13, 14)}
exon_rows, junction_rows, sample_rows = [], [], []
metadata = list(csv.DictReader((a.out / "public_rnaseq_biology.tsv").open(), delimiter="\t"))
for sample in metadata:
    if sample["stage"] != "adult":
        continue
    name = sample["public_name"]
    sample_id = {"sample": name, "condition": sample["condition"],
                 "age_days": sample["age_days"], "sex": sample["sex"]}

    # Parse independently retained STAR junction counts. STAR uses 1-based
    # inclusive intron coordinates; col7 is unique reads, col8 multimappers.
    star = {}
    with (a.rna_data / "aligned" / f"{name}_SJ.out.tab").open() as f:
        for line in f:
            chrom, start, end, strand, motif, annotated, unique, multi, overhang = line.split()
            if chrom == "chr14" and (int(start)-1, int(end)) in juncs.values():
                star[(int(start)-1, int(end))] = (int(unique), int(multi), int(annotated))

    exon_bases = {n: 0 for n in exons}
    junction_reads = {j: 0 for j in juncs}
    junction_fragments = {j: set() for j in juncs}
    with pysam.AlignmentFile(a.rna_data / "aligned" /
                             f"{name}_Aligned.sortedByCoord.out.bam", "rb") as bam:
        for read in bam.fetch("chr14", exons[1][1], exons[17][2]):
            # STAR NH=1 uniquely mapped primaries; retain duplicates
            # because RNA-seq fragment duplication is expression-dependent.
            if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_qcfail:
                continue
            if not read.has_tag("NH") or read.get_tag("NH") != 1:
                continue
            for start, end in read.get_blocks():
                for n, (_, left, right) in exons.items():
                    exon_bases[n] += max(min(end, right) - max(start, left), 0)
            pos = read.reference_start
            for op, length in read.cigartuples:
                if op == 3:  # N: skipped reference (splice intron).
                    for j, coord in juncs.items():
                        if (pos, pos + length) == coord:
                            junction_reads[j] += 1
                            junction_fragments[j].add(read.query_name)
                if op in (0, 2, 3, 7, 8):  # CIGAR consumes reference.
                    pos += length
    for n, (chrom, start, end) in exons.items():
        exon_rows.append({**sample_id, "exon": n, "chrom": chrom, "start": start, "end": end,
                          "aligned_bases": exon_bases[n], "per_base_depth": exon_bases[n]/(end-start)})
    for j, (start, end) in juncs.items():
        unique, multi, annotated = star.get((start, end), (0, 0, None))
        junction_rows.append({**sample_id, "donor_exon": j[0], "acceptor_exon": j[1],
                              "intron_start": start, "intron_end": end,
                              "unique_primary_BAM_reads": junction_reads[j],
                              "distinct_BAM_fragments": len(junction_fragments[j]),
                              "STAR_unique_reads": unique, "STAR_multimapping_reads": multi,
                              "STAR_annotated": annotated})
    floxed = range(6, 13)
    retained = [n for n in exons if n not in floxed]
    f_depth = sum(exon_bases[n] for n in floxed) / sum(exons[n][2]-exons[n][1] for n in floxed)
    r_depth = sum(exon_bases[n] for n in retained) / sum(exons[n][2]-exons[n][1] for n in retained)
    sample_rows.append({**sample_id, "floxed_exons_depth": f_depth, "other_exons_depth": r_depth,
                        "floxed_vs_other_depth": f_depth/r_depth,
                        "junction_5_to_13_unique_BAM_reads": junction_reads[(5,13)],
                        "junction_5_to_13_distinct_BAM_fragments": len(junction_fragments[(5,13)])})
for name, rows in (("bap1_exon_coverage", exon_rows), ("bap1_splice_junctions", junction_rows),
                   ("bap1_deletion_per_library", sample_rows)):
    with (a.out / f"{name}.tsv").open("w") as f:
        w = csv.DictWriter(f, fieldnames=rows[0].keys(), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
print("Controls and mutants, 14 libraries, exon-based and spliced-junction evidence extracted.")
