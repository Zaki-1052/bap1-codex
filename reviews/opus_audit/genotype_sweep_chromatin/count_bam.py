# research/reviews/opus_audit/genotype_sweep_chromatin/count_bam.py
"""Count Bap1 floxed-core, flank and Cre-marker fragments in every BAM in libraries.tsv.

Windows (0-based half-open, mm10):
  core   chr14:31,254,032-31,256,791  exon 6 start to exon 12 end of ENSMUST00000022458
                                      (deleted in Math1-Cre recombined Bap1 fl alleles)
  Ldist  chr14:31,243,400-31,249,000  left flank, Phf7 gene body, no annotated TSS
  prom   chr14:31,249,000-31,253,400  shared Bap1/Phf7 bidirectional promoter and Bap1 exons 1-5
  R      chr14:31,257,400-31,267,400  right flank (Bap1 exons 13-17, Dnah1 3' end)
  flankA = Ldist+prom+R  (the primary's 20 kb flank); flankB = Ldist+R (promoter excluded)
  atoh1_in chr6:64,725,000-64,735,000; atoh1_bg = 1 Mb on each side
  ins_in   chr8:49,660,000-49,835,000 (Math1-Cre insertion site); ins_bg = 2 Mb on each side

Fragment counts (frag_*): read 1 of proper pairs, MAPQ>=30 (and mate MAPQ>=30 when the MQ tag
exists), not secondary/supplementary/QC-fail/duplicate, |TLEN| in 1..2000, assigned by fragment
midpoint. col_* = the same after collapsing identical (start, TLEN) fragments (duplicates are not
marked in these BAMs). read_* = samtools-style counts of all reads overlapping the window with
MAPQ>=30 and flags 3844 excluded (both mates; comparable to ring1b_bam_bap1_counts.tsv).
Single-end BAMs, if any, use each read as a fragment (midpoint of the alignment).
Also records idxstats totals, chrX/chrY fractions (sex) and flowcell:lane of the first read.
"""
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd
import pysam

OUT = Path(__file__).resolve().parent
WIN = {
    "core": [("chr14", 31254032, 31256791)],
    "Ldist": [("chr14", 31243400, 31249000)],
    "prom": [("chr14", 31249000, 31253400)],
    "R": [("chr14", 31257400, 31267400)],
    "atoh1_in": [("chr6", 64725000, 64735000)],
    "atoh1_bg": [("chr6", 63725000, 64725000), ("chr6", 64735000, 65735000)],
    "ins_in": [("chr8", 49660000, 49835000)],
    "ins_bg": [("chr8", 47660000, 49660000), ("chr8", 49835000, 51835000)],
}
PAD = 2000
EXCL = 0x4 | 0x100 | 0x200 | 0x400 | 0x800  # 3844


def frag_counts(bam, chrom, s, e, paired):
    n, seen = 0, set()
    for r in bam.fetch(chrom, max(0, s - PAD), e + PAD):
        if r.flag & EXCL or r.mapping_quality < 30:
            continue
        if paired:
            if not r.is_read1 or not r.is_proper_pair or r.next_reference_id != r.reference_id:
                continue
            if r.has_tag("MQ") and r.get_tag("MQ") < 30:
                continue
            tl = abs(r.template_length)
            if tl == 0 or tl > 2000:
                continue
            start = min(r.reference_start, r.next_reference_start)
            mid = start + tl // 2
            key = (start, tl)
        else:
            start, end = r.reference_start, r.reference_end
            mid = (start + end) // 2
            key = (start, end, r.is_reverse)
        if s <= mid < e:
            n += 1
            seen.add(key)
    return n, len(seen)


def read_counts(bam, chrom, s, e):
    n = 0
    for r in bam.fetch(chrom, s, e):
        if r.flag & EXCL or r.mapping_quality < 30:
            continue
        n += 1
    return n


def one(row):
    t0 = time.time()
    p = row["path"]
    bam = pysam.AlignmentFile(p, "rb")
    first = next(bam.fetch("chr14", 31000000, 32000000), None)
    paired = bool(first.is_paired) if first is not None else True
    fc = ":".join(first.query_name.split(":")[2:4]) if first is not None and first.query_name.count(":") >= 4 else ""
    stats = {s.contig: s.mapped for s in bam.get_index_statistics()}
    tot = sum(stats.values())
    res = {"library": row["library"], "path": p, "paired": paired, "flowcell_lane_first": fc,
           "idx_mapped": tot, "chrX_frac": stats.get("chrX", 0) / tot if tot else float("nan"),
           "chrY_frac": stats.get("chrY", 0) / tot if tot else float("nan")}
    for name, ivs in WIN.items():
        f = c = 0
        for chrom, s, e in ivs:
            a, b = frag_counts(bam, chrom, s, e, paired)
            f += a
            c += b
        res[f"frag_{name}"] = f
        res[f"col_{name}"] = c
    for name in ["core", "Ldist", "prom", "R"]:
        res[f"read_{name}"] = sum(read_counts(bam, *iv) for iv in WIN[name])
    res["seconds"] = round(time.time() - t0, 1)
    return res


def main():
    lib = pd.read_csv(OUT / "libraries.tsv", sep="\t")
    lib = lib[lib.source == "bam"]
    out = OUT / "bam_counts.tsv"
    done = set()
    if out.exists():
        done = set(pd.read_csv(out, sep="\t").library)
    todo = [r for _, r in lib.iterrows() if r["library"] not in done]
    print(time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime()), f"{len(todo)} BAMs to count, {len(done)} done", flush=True)
    rows = []
    with ThreadPoolExecutor(max_workers=3) as ex:
        for res in ex.map(one, todo):
            rows.append(res)
            print(res["library"], res["frag_core"], res["frag_Ldist"] + res["frag_prom"] + res["frag_R"],
                  res["seconds"], flush=True)
            pd.DataFrame(rows).to_csv(OUT / "bam_counts.partial.tsv", sep="\t", index=False)
    new = pd.DataFrame(rows)
    if done:
        new = pd.concat([pd.read_csv(out, sep="\t"), new], ignore_index=True)
    new.to_csv(out, sep="\t", index=False)
    print(time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime()), "wrote", len(new), flush=True)


if __name__ == "__main__":
    sys.exit(main())
