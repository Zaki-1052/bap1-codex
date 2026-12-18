#!/usr/bin/env python
# research/investigations/rna/extract_annotation.py
"""Export GENCODE vM10 gene coordinates and transcript-to-gene relationships."""
import argparse
import csv
import re
from pathlib import Path

parser = argparse.ArgumentParser()
parser.add_argument("gtf", type=Path)
parser.add_argument("directory", type=Path)
args = parser.parse_args()
genes = {}
transcripts = {}
for line in args.gtf.open():
    if line.startswith("#"):
        if line.startswith("##description:"):
            print(line.strip())
        continue
    chrom, source, kind, start, end, score, strand, phase, attrs = line.rstrip("\n").split("\t")
    if kind not in {"gene", "transcript"}:
        continue
    attributes = dict(re.findall(r'([A-Za-z_]+) "([^"]+)"', attrs))
    gene_id = attributes["gene_id"]
    gene_symbol = attributes["gene_name"]
    if kind == "gene":
        assert gene_id not in genes
        genes[gene_id] = (gene_id, gene_id.rsplit(".", 1)[0], gene_symbol,
                          chrom, int(start) - 1, int(end), strand, attributes["gene_type"])
    else:
        tx = attributes["transcript_id"]
        assert tx not in transcripts
        transcripts[tx] = (tx, gene_id, gene_symbol)
for tx, gene_id, gene_symbol in transcripts.values():
    assert genes[gene_id][2] == gene_symbol
for name, header, rows in (
    ("gencode_vM10_genes_bed_coordinates.tsv",
     ["gene_id", "gene_id_unversioned", "gene_symbol", "chrom", "start", "end", "strand", "biotype"],
     genes.values()),
    ("gencode_vM10_transcript_gene.tsv", ["transcript_id", "gene_id", "gene_symbol"], transcripts.values())
):
    with (args.directory / name).open("w") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(header)
        writer.writerows(rows)
print(f"{len(genes)} genes and {len(transcripts)} transcripts exported")
