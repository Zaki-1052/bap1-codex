# research/reviews/opus_audit/gst_young/code/young_calls.py
"""The few young sites that pass FDR < 0.05 when P13 and P12 are pooled (DESeq2 ~ run + genotype, union regions).

Reports: overlap with adult lab calls and the enrichment over the union background; per-run young effects;
nearest GENCODE vM25 gene (gene TSS, any biotype); adult per-site effects (250917 run, DESeq2 MLE).
Output: results/young_pooled_calls.tsv, results/young_pooled_overlap.tsv
"""
import gzip
from pathlib import Path

import bioframe as bf
import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parents[1]
RES = HERE / "results"
SCR = Path("/data2/codex/work/scratch/opus_audit/gst_young")
GTF = "/data2/codex/repos/mariner_hi-c/abc/reference/gencode.vM25.annotation.gtf.gz"

u = pd.read_csv(RES / "regions_union.tsv.gz", sep="\t")
r = pd.read_csv(SCR / "deseq_union_young7v7_run.tsv.gz", sep="\t").merge(u, on="rid")
for d in ("P13_5v5", "P12_2v2", "a250917_5v5", "a250724_2v2", "adult14"):
    x = pd.read_csv(SCR / f"deseq_union_{d}.tsv.gz", sep="\t")[["rid", "lfc", "padj"]]
    r = r.merge(x.rename(columns={"lfc": f"lfc_{d}", "padj": f"padj_{d}"}), on="rid", how="left")
s = r[r.padj < 0.05].copy()

genes = []
with gzip.open(GTF, "rt") as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        f = line.split("\t", 9)
        if f[2] != "gene":
            continue
        name = f[8].split('gene_name "')[1].split('"')[0]
        btype = f[8].split('gene_type "')[1].split('"')[0]
        tss = int(f[3]) - 1 if f[6] == "+" else int(f[4]) - 1
        genes.append((f[0], tss, tss + 1, name, btype))
G = pd.DataFrame(genes, columns=["chrom", "start", "end", "gene", "gene_type"])
S = s.rename(columns={"a": "start", "b": "end"})
near = bf.closest(S[["chrom", "start", "end", "rid"]], G, suffixes=("", "_g"))
s = s.merge(near[["rid", "gene_g", "gene_type_g", "distance"]].rename(
    columns={"gene_g": "nearest_gene", "gene_type_g": "nearest_gene_type", "distance": "dist_to_tss"}), on="rid")
cols = ["chrom", "a", "b", "baseMean", "lfc", "padj", "in_adult", "adult_sig_up", "adult_sig_down",
        "lfc_P13_5v5", "lfc_P12_2v2", "lfc_a250917_5v5", "lfc_a250724_2v2", "lfc_adult14", "padj_adult14",
        "nearest_gene", "nearest_gene_type", "dist_to_tss"]
s.sort_values("padj")[cols].to_csv(RES / "young_pooled_calls.tsv", sep="\t", index=False)

rows = []
for lab in ("adult_sig_down", "adult_sig_up", "in_adult"):
    a = int(s[lab].sum()); b = len(s) - a
    c = int(r[lab].sum()) - a; d = len(r) - len(s) - c
    orr, p = stats.fisher_exact([[a, b], [c, d]])
    rows.append(dict(feature=lab, young_calls_with=a, young_calls=len(s), other_with=c, other=len(r) - len(s),
                     odds_ratio=orr, fisher_p=p))
O = pd.DataFrame(rows)
O.to_csv(RES / "young_pooled_overlap.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(O.to_string())
print(s.sort_values("padj")[cols].to_string())
print("down", int((s.lfc < 0).sum()), "up", int((s.lfc > 0).sum()),
      "P13 lfc<0", int((s.lfc_P13_5v5 < 0).sum()), "P12 lfc<0", int((s.lfc_P12_2v2 < 0).sum()),
      "adult250917 lfc<0", int((s.lfc_a250917_5v5 < 0).sum()), "adult250724 lfc<0", int((s.lfc_a250724_2v2 < 0).sum()))
