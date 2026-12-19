# research/reviews/opus_audit/align_filters/code/diffbind_counts.py
"""Count fragments in a lab DiffBind consensus site set under read-filter settings, emulating
DiffBind 3 dba.count (summarizeOverlaps, IntersectionNotEmpty, inter.feature=TRUE, paired-end,
ScanBamParam(mapqFilter = mapQCth), default mapQCth = 15, duplicates kept).

Emulation differences (validated against the lab's normalized counts in the README):
  * overlap is taken on the whole fragment [left, left+span), not on the two mates' aligned bases;
  * a fragment touching two sites is dropped as ambiguous (inter.feature=TRUE);
  * duplicates are collapsed by (chrom, left, span) because the lab's `sorted/` BAMs carry no
    duplicate flags (MarkDuplicates ran on a copy), so bRemoveDuplicates=TRUE would remove nothing.
Library size per setting = reads passing the MAPQ threshold / 2 over all chromosomes
(countBam(param)$records / 2, as pv.getCountsLowMem does), over unique pairs for collapsed settings.

Usage: python diffbind_counts.py SITES OUTPREFIX LIBTABLE
  SITES     lab *_normalized_counts.csv (seqnames,start,end; 1-based closed) or a BED (0-based)
  LIBTABLE  TSV: column, parquet, kind (lab|public), condition, pair
"""
import sys
import time

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

SETTINGS = {"Q0": (0, False), "Q10": (10, False), "Q15": (15, False), "Q30": (30, False),
            "Q0D": (0, True), "Q15D": (15, True), "Q30D": (30, True)}
CODE = {f"chr{i}": i for i in range(1, 20)}
CODE.update({"chrX": 20, "chrY": 21, "chrM": 22})


def load_sites(path):
    if path.endswith(".csv"):
        s = pd.read_csv(path, usecols=["seqnames", "start", "end"])
        s = pd.DataFrame({"chrom": s.seqnames, "start0": s.start - 1, "end0": s.end})
    else:
        s = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start0", "end0"])
    s["site"] = np.arange(len(s))
    s["ch"] = s.chrom.map(CODE)
    if s.ch.isna().any():
        # unplaced/random contigs are lumped as code 23 in the fragment parquets, so their sites
        # cannot be counted; drop them (reported) and keep the original site index
        print(f"dropping {int(s.ch.isna().sum())} sites on unplaced contigs: {sorted(s.chrom[s.ch.isna()].unique())}",
              file=sys.stderr)
        s = s[s.ch.notna()].copy()
    return s


def count_sites(sites, ch, left, span):
    out = np.zeros(int(sites.site.max()) + 1, np.int64)
    for c, g in sites.groupby("ch"):
        g = g.sort_values("start0")
        st, en, ids = g.start0.to_numpy(), g.end0.to_numpy(), g.site.to_numpy()
        # sites may touch or share one boundary base (2 cases in the MeCP2 run); the first/last
        # search below stays exact as long as ends are non-decreasing (no site contains another)
        if (np.diff(en) < 0).any():
            raise SystemExit(f"nested sites on contig code {c}")
        m = ch == c
        l = left[m]
        r = l + span[m]
        first = np.searchsorted(en, l, side="right")       # first site with end > l
        last = np.searchsorted(st, r, side="left") - 1      # last site with start < r
        one = (last == first) & (first < len(st))
        out += np.bincount(ids[first[one]], minlength=len(out))
    return out


def main(sites_path, outprefix, libtable):
    sites = load_sites(sites_path)
    libs = pd.read_csv(libtable, sep="\t")
    counts = {k: {} for k in SETTINGS}
    lsz = []
    for r in libs.itertuples(index=False):
        t0 = time.time()
        if r.kind == "lab":
            t = pq.read_table(r.parquet, columns=["ch", "left", "span", "mq1", "mq2"]).to_pandas()
            mq1, mq2 = t.mq1.to_numpy(), t.mq2.to_numpy()
        else:
            t = pq.read_table(r.parquet, columns=["ch", "left", "span", "mapq"]).to_pandas()
            mq1 = mq2 = t.mapq.to_numpy()   # pair minimum only; per-read MAPQ not stored
        ch = t.ch.to_numpy().astype(np.int64)
        left = t.left.to_numpy().astype(np.int64)
        span = t.span.to_numpy().astype(np.int64)
        del t
        key = (ch << 44) | (left << 16) | span
        order = np.argsort(key, kind="stable")
        ks = key[order]
        firstocc = np.empty(ks.size, bool)
        firstocc[0] = True
        firstocc[1:] = ks[1:] != ks[:-1]
        uniq = np.zeros(ks.size, bool)
        uniq[order[firstocc]] = True
        pairmin = np.minimum(mq1, mq2)
        for name, (q, dedup) in SETTINGS.items():
            base = uniq if dedup else np.ones(ch.size, bool)
            sel = base & (pairmin >= q)
            counts[name][r.column] = count_sites(sites, ch[sel], left[sel], span[sel])[sites.site.to_numpy()]
            reads = int(((mq1 >= q) & base).sum() + ((mq2 >= q) & base).sum())
            lsz.append({"column": r.column, "setting": name, "libsize_reads_div2": reads / 2,
                        "pairs_both_pass": int(sel.sum()), "pairs_total": int(ch.size)})
        print(f"{r.column} {time.time() - t0:.0f}s", file=sys.stderr, flush=True)
    for name in SETTINGS:
        df = pd.DataFrame(counts[name])
        df.insert(0, "site", sites.site.to_numpy())
        df.to_csv(f"{outprefix}_counts_{name}.tsv.gz", sep="\t", index=False)
    pd.DataFrame(lsz).to_csv(f"{outprefix}_libsizes.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3])
