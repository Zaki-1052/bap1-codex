# research/reviews/opus_audit/offset_marks/code/depth_check.py
"""Is the base track (X.bam_norm.bw) a depth-normalized (RPKM) track, and is X.bam_norm_rnorm.bw = base / nf?

For each library:
  1. N = mapped reads from `samtools idxstats` (sum of column 3), as deepTools bamCoverage uses for RPKM.
  2. On one chromosome, count reads (each mate separately, all mapped records, no MAPQ or duplicate filter,
     no extension) overlapping each 50 bp bin -- bamCoverage defaults in create_bams.sh line 36.
  3. Compare with base track values x (N / 1e6) x (50 / 1000): the RPKM scale. Report the fitted constant
     (sum of counts / sum of base values) relative to N/1e6*0.05, and the max absolute difference.
  4. Report rnorm / base on the same bins (1/nf of the percentile run).
Attempt 1 (logs/depth_check_attempt1.log) showed that the BAMs now on disk were later filtered to proper
pairs (@PG samtools view -f 3 -F 4 -F 8, BAM mtime after the bigwig), so their N is not the N bamCoverage
used. Added: the base track's own scale. RPKM values are integer read counts x 1e6/(N' x 0.05), so the
smallest non-zero value v_min = 1e6/(N' x 0.05); N' is the mapped-read total bamCoverage divided by.
Report N', the fraction of intervals that are integer multiples of v_min, and the correlation and
sum ratio between the implied integer counts and the counts from the filtered BAM.
"""
import subprocess, sys, time
import numpy as np, pysam, pyBigWig

BIN = 50
SAMTOOLS = "/data2/codex/work/environments/mariner_env/bin/samtools"


def binned(bw, chrom, n):
    out = np.zeros(n, dtype=np.float64)
    a = np.asarray(bw.intervals(chrom), dtype=np.float64)
    s, e, v = a[:, 0].astype(np.int64), a[:, 1].astype(np.int64), a[:, 2]
    nb = (e - s + BIN - 1) // BIN
    idx = np.repeat(s // BIN, nb) + (np.arange(nb.sum()) - np.repeat(np.cumsum(nb) - nb, nb))
    out[idx] = np.repeat(v, nb)
    return out


def main():
    bam, base, rnorm, chrom, label = sys.argv[1:6]
    st = subprocess.run([SAMTOOLS, "idxstats", bam], capture_output=True, text=True, check=True).stdout
    mapped = sum(int(l.split("\t")[2]) for l in st.strip().split("\n"))
    auto_mapped = sum(int(l.split("\t")[2]) for l in st.strip().split("\n") if l.split("\t")[0] in [f"chr{i}" for i in range(1, 20)])
    b = pyBigWig.open(base); r = pyBigWig.open(rnorm)
    L = b.chroms(chrom); n = (L + BIN - 1) // BIN
    cnt = np.zeros(n, dtype=np.int64)
    f = pysam.AlignmentFile(bam)
    nreads = 0
    for rd in f.fetch(chrom):
        if rd.is_unmapped:
            continue
        nreads += 1
        last = -1
        for s, e in rd.get_blocks():
            si, ei = s // BIN, (e - 1) // BIN
            si = max(si, last + 1)
            if ei >= si:
                cnt[si:ei + 1] += 1
                last = ei
    x = binned(b, chrom, n); y = binned(r, chrom, n)
    scale = mapped / 1e6 * BIN / 1000
    pred = x * scale
    fitted = cnt.sum() / x.sum()
    ok = x >= 1
    vals = np.asarray(b.intervals(chrom), dtype=np.float64)[:, 2]
    vmin = vals[vals > 0].min()
    integer_frac = np.mean(np.abs(vals[vals > 0] / vmin - np.round(vals[vals > 0] / vmin)) < 1e-3)
    n_prime = 1e6 / (BIN / 1000 * vmin)
    dt_counts = np.round(x / vmin)
    print(f"{time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}\t{label}\tN_prime_from_vmin={n_prime:.0f}\t"
          f"N_prime/N_bam={n_prime/mapped:.4f}\tinteger_multiple_frac={integer_frac:.5f}\t"
          f"r(implied_counts,bam_counts)={np.corrcoef(dt_counts, cnt)[0,1]:.5f}\t"
          f"sum_bam_counts/sum_implied={cnt.sum()/dt_counts.sum():.5f}", flush=True)
    print(f"{time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}\t{label}\tmapped_reads={mapped}\tautosomal_mapped={auto_mapped}\t"
          f"{chrom}_reads={nreads}\tRPKM_scale={scale:.6f}\tfitted_scale={fitted:.6f}\tfitted/RPKM={fitted/scale:.6f}\t"
          f"max_abs(count-base*scale)={np.abs(cnt - pred).max():.4f}\tbins_exact(<0.01)={np.mean(np.abs(cnt-pred)<0.01):.6f}\t"
          f"rnorm/base_median={np.median(y[ok]/x[ok]):.5f}\trnorm/base_total={y.sum()/x.sum():.5f}", flush=True)


if __name__ == "__main__":
    main()
