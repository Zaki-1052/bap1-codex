# research/reviews/opus_audit/diffbind_runs/code/count_windows.py
# Count properly paired, MAPQ>=15 read-1 records (one per fragment) whose
# alignment overlaps each window. Used only to identify which grouping of the
# libraries an archived DiffBind run used (label_partition.py), so the counting
# rule need not match DiffBind exactly.
# Usage: count_windows.py <windows.bed (0-based)> <out.tsv> <bam>...
import sys, datetime as dt
import pysam
def one(bam):
    win = [l.rstrip("\n").split("\t")[:3] for l in open(sys.argv[1])]
    out = []
    with pysam.AlignmentFile(bam) as f:
        for c, s, e in win:
            n = 0
            for r in f.fetch(c, int(s), int(e)):
                if r.is_proper_pair and r.is_read1 and not r.is_secondary and not r.is_supplementary and r.mapping_quality >= 15:
                    n += 1
            out.append(n)
    return out
if __name__ == "__main__":
    bams = sys.argv[3:]
    print(f"[{dt.datetime.now(dt.timezone.utc):%Y-%m-%d %H:%M:%S} UTC] counting {len(bams)} BAMs", flush=True)
    # sequential: multiprocessing semaphores are unavailable in this sandbox
    # (OSError: [Errno 30] Read-only file system on the first attempt)
    cols = [one(b) for b in bams]
    win = [l.rstrip("\n").split("\t")[:3] for l in open(sys.argv[1])]
    with open(sys.argv[2], "w") as fh:
        for i, w in enumerate(win):
            fh.write("\t".join(w + [str(c[i]) for c in cols]) + "\n")
    print(f"[{dt.datetime.now(dt.timezone.utc):%Y-%m-%d %H:%M:%S} UTC] wrote {sys.argv[2]}; totals " + ", ".join(str(sum(c)) for c in cols), flush=True)
