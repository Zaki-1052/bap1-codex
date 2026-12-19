# research/reviews/opus_audit/fix_rerun/verify/code/check1_converter.py
"""Check 1: independent test of the fixed research/code/opus/bam_fragments.py against the BAM.

Independent of the converter's samtools|awk route: pysam reads every primary record on chr1-19 and
collates mates by QNAME within each chromosome. Per chromosome it reports
  samtools_r1   samtools view -c -f 66 -F 2304 BAM chrN (separate samtools count)
  r1, r2        primary proper-pair read-1 / read-2 records (pysam)
  r1_unique_qname   distinct QNAMEs among r1 (no pair counted twice if == r1)
  r1_diffchr, r1_tlen0, r1_span_ge_65535   records each converter filter drops
  expected      r1 kept under the converter's rule
  parquet       rows of the new parquet for that chromosome
  multiset_r1   parquet (left, span, mapq) == pysam read-1 route (left=min(pos,mpos), span=|tlen|, read-1 mapq)
  multiset_r2   parquet (left, span) == read-2 route (same rule applied to read-2 records)
  coord_agree   fraction of kept pairs where left == min(start1,start2) and span == max(end1,end2)-left
                (fragment from the two mates' aligned coordinates, no TLEN)
  q30_r1, q30_pairmin  read-1 MAPQ>=30 vs min(MAPQ1, MAPQ2)>=30 among kept pairs
  old_rows, old_is_tlenpos_subset   superseded half-pair rows; old multiset == new rows with tlen_pos==1
Usage: python check1_converter.py BAM NEW.parquet OLD.parquet OUT.tsv
"""
import subprocess
import sys
from datetime import datetime, timezone

import numpy as np
import pandas as pd
import pysam
import pyarrow.parquet as pq

SAMTOOLS = "/data2/codex/work/environments/mariner_env/bin/samtools"
BAM, NEW, OLD, OUT = sys.argv[1:5]
newdf = pq.read_table(NEW).to_pandas()
olddf = pq.read_table(OLD).to_pandas()


def srt(a):
    return a[np.lexsort(a.T[::-1])]


rows = []
bam = pysam.AlignmentFile(BAM, "rb")
for i in range(1, 20):
    c = f"chr{i}"
    st = subprocess.run([SAMTOOLS, "view", "-c", "-f", "66", "-F", "2304", BAM, c], check=True,
                        capture_output=True, text=True).stdout.strip()
    r1, r2 = {}, {}
    n_r1 = n_r2 = diffchr = tlen0 = big = 0
    names_r1 = []
    for a in bam.fetch(c):
        if a.is_secondary or a.is_supplementary or not a.is_proper_pair:
            continue
        rec = (a.reference_start, a.reference_end, a.next_reference_start, a.template_length, a.mapping_quality,
               a.next_reference_id == a.reference_id)
        if a.is_read1:
            n_r1 += 1
            names_r1.append(a.query_name)
            r1[a.query_name] = rec
        elif a.is_read2:
            n_r2 += 1
            r2[a.query_name] = rec
    uq = len(set(names_r1))
    k1, k2, coord_ok, q30_r1, q30_min, both = [], [], 0, 0, 0, 0
    for q, (s, e, ms, tl, mq, same) in r1.items():
        if not same:
            diffchr += 1; continue
        if tl == 0:
            tlen0 += 1; continue
        left, span = min(s, ms), abs(tl)
        if not (0 < span < 65535):
            big += 1; continue
        k1.append((left, span, mq))
        m = r2.get(q)
        if m is not None:
            both += 1
            fl = min(s, m[0]); fe = max(e, m[1])
            coord_ok += (fl == left) and (fe - fl == span)
            q30_r1 += mq >= 30
            q30_min += min(mq, m[4]) >= 30
    for q, (s, e, ms, tl, mq, same) in r2.items():
        if same and tl != 0 and 0 < abs(tl) < 65535:
            k2.append((min(s, ms), abs(tl)))
    sub = newdf[newdf.ch == i]
    pqa = srt(sub[["left", "span", "mapq"]].to_numpy(np.int64))
    a1 = srt(np.array(k1, dtype=np.int64).reshape(-1, 3))
    a2 = srt(np.array(k2, dtype=np.int64).reshape(-1, 2))
    p2 = srt(sub[["left", "span"]].to_numpy(np.int64))
    osub = srt(olddf[olddf.ch == i][["left", "span", "mapq"]].to_numpy(np.int64))
    tp = srt(sub[sub.tlen_pos == 1][["left", "span", "mapq"]].to_numpy(np.int64))
    rows.append({"chrom": c, "samtools_r1": int(st), "r1": n_r1, "r2": n_r2, "r1_unique_qname": uq,
                 "r1_diffchr": diffchr, "r1_tlen0": tlen0, "r1_span_ge_65535": big,
                 "expected": len(k1), "parquet": len(sub),
                 "multiset_r1": bool(a1.shape == pqa.shape and (a1 == pqa).all()),
                 "multiset_r2": bool(a2.shape == p2.shape and (a2 == p2).all()),
                 "pairs_both_mates": both, "coord_agree": coord_ok / max(both, 1),
                 "q30_r1": q30_r1, "q30_pairmin": q30_min, "old_rows": len(osub),
                 "old_is_tlenpos_subset": bool(osub.shape == tp.shape and (osub == tp).all()),
                 "tlen_pos_frac": float(sub.tlen_pos.mean())})
    print(datetime.now(timezone.utc).isoformat(), rows[-1], flush=True)
D = pd.DataFrame(rows)
tot = D.sum(numeric_only=True)
print("TOTAL samtools_r1", int(tot.samtools_r1), "pysam r1", int(tot.r1), "r2", int(tot.r2), "unique qname", int(tot.r1_unique_qname),
      "diffchr", int(tot.r1_diffchr), "tlen0", int(tot.r1_tlen0), "span>=65535", int(tot.r1_span_ge_65535),
      "expected", int(tot.expected), "parquet", int(tot.parquet), "new/old", tot.parquet / tot.old_rows,
      "all multiset_r1", bool(D.multiset_r1.all()), "all multiset_r2", bool(D.multiset_r2.all()),
      "coord_agree", tot.pairs_both_mates and (D.coord_agree * D.pairs_both_mates).sum() / tot.pairs_both_mates,
      "q30_r1", int(tot.q30_r1), "q30_pairmin", int(tot.q30_pairmin), "old subset", bool(D.old_is_tlenpos_subset.all()))
D.to_csv(OUT, sep="\t", index=False, float_format="%.6f")
