# research/reviews/opus_audit/genotype_sweep_chromatin/fastq_realign.py
"""Stage 2 for the 260812 FASTQ libraries.

From each library's mini-index SAM (fastq_prefilter.sh): collect both mates of every pair with
any aligned mate, restore original read orientation, trim 3' adapter read-through at the first
'AGATCGGAAGAGC' (TruSeq-type adapter start, as seen in the raw reads), count P1 cre pairs (any
mate aligned to the cre contig with >=50 aligned bases and MAPQ>=10), then realign the pairs
end-to-end to the full lab Bowtie 2 mm10 index with the lab's options (--dovetail --phred33)
and count fragments with the count_bam.py rules (read 1 of proper pairs, MAPQ>=30, mate MAPQ>=30,
|TLEN| 1..2000, midpoint in window; raw and position-collapsed) in the Bap1 windows and in
chrY:700,000-1,400,000. Total read pairs come from the stage-1 Bowtie 2 log.
Usage: fastq_realign.py <library> [<library> ...]   (writes scratch files, appends fastq_counts.tsv)
"""
import re
import subprocess
import sys
import time
from pathlib import Path

import pandas as pd
import pysam

OUT = Path(__file__).resolve().parent
S = Path("/data2/codex/work/scratch/opus_audit/genotype_sweep_chromatin")
BT = "/data2/codex/work/environments/mariner_env/bin/bowtie2"
ST = "/data2/codex/work/environments/mariner_env/bin/samtools"
INDEX = "/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10"
ADAPTER = "AGATCGGAAGAGC"
sys.path.insert(0, str(OUT))
from count_bam import WIN, frag_counts  # noqa: E402

COMP = str.maketrans("ACGTN", "TGCAN")


def trim(seq, qual):
    i = seq.find(ADAPTER)
    if i >= 0:
        seq, qual = seq[:i], qual[:i]
    return seq, qual


def extract(lib):
    d = S / "fastq" / lib
    pairs, cre = {}, set()
    with pysam.AlignmentFile(str(d / "mini.sam"), "r", check_sq=False) as sam:
        for a in sam:
            if a.is_secondary or a.is_supplementary:
                continue
            seq, qual = a.query_sequence, "".join(chr(q + 33) for q in a.query_qualities)
            if a.is_reverse:
                seq, qual = seq.translate(COMP)[::-1], qual[::-1]
            pairs.setdefault(a.query_name, [None, None])[0 if a.is_read1 else 1] = (seq, qual)
            if (not a.is_unmapped and a.reference_name == "cre" and a.mapping_quality >= 10
                    and a.query_alignment_length >= 50):
                cre.add(a.query_name)
    n = 0
    with open(d / "hits_R1.fq", "w") as f1, open(d / "hits_R2.fq", "w") as f2:
        for name, (m1, m2) in pairs.items():
            if m1 is None or m2 is None:
                continue
            s1, q1 = trim(*m1)
            s2, q2 = trim(*m2)
            if len(s1) < 20 or len(s2) < 20:
                continue
            f1.write(f"@{name}\n{s1}\n+\n{q1}\n")
            f2.write(f"@{name}\n{s2}\n+\n{q2}\n")
            n += 1
    return len(pairs), n, len(cre), next(iter(pairs), "")


def total_pairs(lib):
    txt = (S / "fastq" / lib / "mini.bowtie2.log").read_text()
    m = re.search(r"^(\d+) reads; of these:", txt, re.M)
    if not m:
        raise SystemExit(f"{lib}: cannot parse total reads from stage-1 log")
    return int(m.group(1))


def realign(lib):
    d = S / "fastq" / lib
    cmd = (f"{BT} -p 3 --dovetail --phred33 -x {INDEX} -1 {d}/hits_R1.fq -2 {d}/hits_R2.fq "
           f"2> {d}/full.bowtie2.log | {ST} sort -@2 -o {d}/full.bam - && {ST} index {d}/full.bam")
    subprocess.run(cmd, shell=True, check=True, executable="/bin/bash")
    return d / "full.bam"


def count(lib, bam_path):
    bam = pysam.AlignmentFile(str(bam_path))
    res = {}
    for name in ["core", "Ldist", "prom", "R"]:
        f = c = 0
        for chrom, s, e in WIN[name]:
            a, b = frag_counts(bam, chrom, s, e, True)
            f += a
            c += b
        res[f"frag_{name}"], res[f"col_{name}"] = f, c
    res["frag_chrY"], res["col_chrY"] = frag_counts(bam, "chrY", 700000, 1400000, True)
    return res


def main():
    out = OUT / "fastq_counts.tsv"
    old = pd.read_csv(out, sep="\t") if out.exists() else pd.DataFrame()
    rows = []
    for lib in sys.argv[1:]:
        t0 = time.time()
        n_pairs, n_written, n_cre, first = extract(lib)
        bam = realign(lib)
        res = count(lib, bam)
        tot = total_pairs(lib)
        fc = ":".join(first.split(":")[2:4]) if first.count(":") >= 4 else ""
        flankA = res["col_Ldist"] + res["col_prom"] + res["col_R"]
        row = {"library": lib, "total_pairs": tot, "prefilter_pairs": n_pairs, "realigned_pairs": n_written,
               "cre_pairs": n_cre, "cre_per_10M": n_cre / tot * 1e7, "flowcell_lane": fc, **res,
               "chrY_per_flank": res["col_chrY"] / flankA if flankA else float("nan"),
               "seconds": round(time.time() - t0, 1)}
        rows.append(row)
        print(time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime()), row, flush=True)
    new = pd.DataFrame(rows)
    if len(old):
        old = old[~old.library.isin(new.library)]
        new = pd.concat([old, new], ignore_index=True)
    new.to_csv(out, sep="\t", index=False, float_format="%.5g")


if __name__ == "__main__":
    main()
