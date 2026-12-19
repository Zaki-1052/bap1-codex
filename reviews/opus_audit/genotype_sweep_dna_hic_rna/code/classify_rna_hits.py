# research/reviews/opus_audit/genotype_sweep_dna_hic_rna/code/classify_rna_hits.py
"""Count Bap1 exon k-mer coverage and junction reads in the grep-selected RNA reads.

Input: one text file per library mate, one read sequence per line (output of rna_stream.sh),
and the k-mer map from rna_kmers.py. For every read, every 25-mer is looked up; each
k-mer hit adds one to its feature. A read counts once for each feature it touches.

Per library:
  exon depth      k-mer hits in exon N / k-mers in exon N (one orientation); proportional
                  to read coverage across the exon (a read covering a k-mer position hits it
                  once, whichever strand it comes from)
  floxed_vs_other k-mer-hit depth over exons 6-12 / depth over exons 1-5 and 13-17,
                  pooled by k-mer count as in Astra's base-weighted ratio
  junction reads  reads containing >= 1 k-mer of junc_5_13 (recombined allele) or of the
                  canonical junc_5_6 and junc_12_13
Mates are counted as separate reads (the grep keeps no read names).
"""
import argparse
from pathlib import Path

import pandas as pd

K = 25


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--hits", required=True, type=Path)
    p.add_argument("--kmers", required=True, type=Path)
    p.add_argument("--inputs", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    a = p.parse_args()
    km = pd.read_csv(a.kmers / "bap1_kmer_map.tsv", sep="\t")
    kmap = dict(zip(km.kmer, km.feature))
    exons = pd.read_csv(a.kmers / "bap1_exons_vM10.tsv", sep="\t").set_index("exon")
    lib = pd.read_csv(a.inputs, sep="\t")
    rows, feat_rows = [], []
    for r in lib.itertuples():
        files = [a.hits / f"{r.name}_{m}.hits.txt" for m in (1, 2)]
        if not all(f.exists() for f in files):
            continue
        kmer_hits, read_hits = {}, {}
        n_lines = 0
        for f in files:
            with open(f) as fh:
                for line in fh:
                    s = line.strip()
                    n_lines += 1
                    seen = set()
                    for i in range(len(s) - K + 1):
                        feat = kmap.get(s[i:i + K])
                        if feat is not None:
                            kmer_hits[feat] = kmer_hits.get(feat, 0) + 1
                            seen.add(feat)
                    for feat in seen:
                        read_hits[feat] = read_hits.get(feat, 0) + 1
        depth = {}
        for n in exons.index:
            nk = int(exons.loc[n, "kmers_per_orientation"])
            hits = kmer_hits.get(f"exon_{n}", 0)
            depth[n] = hits / nk if nk else float("nan")
            feat_rows.append({"library": r.name, "stage": r.stage, "condition": r.condition,
                              "feature": f"exon_{n}", "kmers": nk, "kmer_hits": hits,
                              "reads": read_hits.get(f"exon_{n}", 0), "depth": depth[n]})
        for j in ("junc_4_5", "junc_5_6", "junc_12_13", "junc_13_14", "junc_5_13"):
            feat_rows.append({"library": r.name, "stage": r.stage, "condition": r.condition,
                              "feature": j, "kmers": 10, "kmer_hits": kmer_hits.get(j, 0),
                              "reads": read_hits.get(j, 0), "depth": float("nan")})
        flox = list(range(6, 13))
        other = [n for n in exons.index if n not in flox]
        fk = sum(int(exons.loc[n, "kmers_per_orientation"]) for n in flox)
        ok = sum(int(exons.loc[n, "kmers_per_orientation"]) for n in other)
        fh_ = sum(kmer_hits.get(f"exon_{n}", 0) for n in flox)
        oh_ = sum(kmer_hits.get(f"exon_{n}", 0) for n in other)
        rows.append({"library": r.name, "accession": r.accession, "stage": r.stage,
                     "condition": r.condition, "selected_reads": n_lines,
                     "floxed_kmer_hits": fh_, "other_kmer_hits": oh_,
                     "floxed_depth": fh_ / fk, "other_depth": oh_ / ok,
                     "floxed_vs_other_depth": (fh_ / fk) / (oh_ / ok) if oh_ else float("nan"),
                     "junc_5_13_reads": read_hits.get("junc_5_13", 0),
                     "junc_5_6_reads": read_hits.get("junc_5_6", 0),
                     "junc_12_13_reads": read_hits.get("junc_12_13", 0),
                     "junc_4_5_reads": read_hits.get("junc_4_5", 0),
                     "junc_13_14_reads": read_hits.get("junc_13_14", 0)})
    out = pd.DataFrame(rows)
    out["frac_5_13_of_exon5_out"] = out.junc_5_13_reads / (out.junc_5_13_reads + out.junc_5_6_reads)
    a.out.mkdir(parents=True, exist_ok=True)
    out.to_csv(a.out / "rna_kmer_per_library.tsv", sep="\t", index=False, float_format="%.5g")
    pd.DataFrame(feat_rows).to_csv(a.out / "rna_kmer_features.tsv", sep="\t", index=False, float_format="%.5g")
    pd.set_option("display.width", 250)
    print(out.drop(columns=["accession"]).to_string(index=False, float_format=lambda x: f"{x:.3f}"))


if __name__ == "__main__":
    main()
