# research/reviews/opus_audit/genotype_sweep_chromatin/verify/v_h2az_identity.py
"""Verifier check of the early H2A.Zac mut3 <-> H2A.Zub mut2 antibody-profile swap, on a
different chromosome (chr11) and with a different metric set than the auditor (chr19).

For each early H2A.Z-family BAM: read-1 MAPQ>=30 proper-pair fragment midpoints on chr11.
  * tss_frac: fraction of fragments within 1 kb of any GENCODE vM25 *transcript* TSS on chr11
  * profile: counts in 10 kb bins on chr11 -> log2(cpm+1)
Identity: Pearson correlation of each library's profile with the leave-one-out mean profile of
each labelled mark (H2AZ, H2AZac, H2AZub), using all other libraries carrying that label.
Usage: python v_h2az_identity.py GTF OUT.tsv name=path ...
"""
import gzip
import sys

import numpy as np
import pysam

CHROM = "chr11"
BIN = 10_000


def tss_positions(gtf):
    pos = set()
    with gzip.open(gtf, "rt") as f:
        for line in f:
            if not line.startswith(CHROM + "\t"):
                continue
            x = line.split("\t")
            if x[2] != "transcript":
                continue
            pos.add(int(x[3]) - 1 if x[6] == "+" else int(x[4]) - 1)
    return np.array(sorted(pos))


def main():
    gtf, out = sys.argv[1], sys.argv[2]
    libs = [a.split("=", 1) for a in sys.argv[3:]]
    tss = tss_positions(gtf)
    rows, prof = [], {}
    for name, path in libs:
        bam = pysam.AlignmentFile(path)
        L = bam.get_reference_length(CHROM)
        mids = []
        for r in bam.fetch(CHROM):
            if r.flag & 3844 or r.mapping_quality < 30 or not r.is_read1 or not r.is_proper_pair:
                continue
            tl = abs(r.template_length)
            if tl == 0 or tl > 2000:
                continue
            mids.append(min(r.reference_start, r.next_reference_start) + tl // 2)
        m = np.sort(np.array(mids))
        i = np.searchsorted(tss, m)
        d = np.minimum(np.abs(m - tss[np.clip(i - 1, 0, len(tss) - 1)]), np.abs(tss[np.clip(i, 0, len(tss) - 1)] - m))
        h = np.bincount(m // BIN, minlength=L // BIN + 1).astype(float)
        prof[name] = np.log2(h / h.sum() * 1e6 + 1)
        rows.append({"library": name, "n_chr11": len(m), "tss_frac_1kb": float((d <= 1000).mean())})
        print(name, len(m), round(rows[-1]["tss_frac_1kb"], 4), flush=True)
    mark = {n: n.split("_")[0] for n, _ in libs}
    for r in rows:
        for mk in ("H2AZ", "H2AZac", "H2AZub"):
            others = [n for n in prof if mark[n] == mk and n != r["library"]]
            c = np.mean([prof[n] for n in others], axis=0)
            r[f"r_{mk}"] = float(np.corrcoef(prof[r["library"]], c)[0, 1])
        r["best"] = max(("H2AZ", "H2AZac", "H2AZub"), key=lambda k: r[f"r_{k}"])
        r["label_mark"] = mark[r["library"]]
    keys = list(rows[0].keys())
    with open(out, "w") as f:
        f.write("\t".join(keys) + "\n")
        for r in rows:
            f.write("\t".join(f"{r[k]:.4f}" if isinstance(r[k], float) else str(r[k]) for k in keys) + "\n")


if __name__ == "__main__":
    main()
