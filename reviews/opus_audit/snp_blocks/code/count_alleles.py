# research/reviews/opus_audit/snp_blocks/code/count_alleles.py
"""Count reference / alternative / other read bases at known strain SNP sites in one BAM.

Filters: proper pairs only, MAPQ >= --mapq, base quality >= --bq, no secondary/supplementary/QC-fail/
duplicate-flagged records. Duplicate fragments are collapsed by (chrom, start, mate start, flag bits for
mate number and strands): in coordinate-sorted BAMs duplicates share a start, so the key set is reset at
each new start; in unsorted BAMs a global key set is used. Overlapping mates: read 2 does not count sites
inside the approximate span of read 1 ([mate start, mate start + read-2 query length)), so each fragment
contributes one base per site (approximation for spliced RNA reads).

The read base is compared with the known mm10 REF and strain ALT, so the reference used for alignment
(full or hard-masked mm10) does not enter the call itself. Sites N in the lab's masked reference are
counted anyway and filtered downstream for lab BAMs.

Usage: python count_alleles.py --sites sites.npz --bam in.bam --out out.npz [--unsorted]
"""
import argparse, sys, time
import numpy as np
import pysam


def log(*a):
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), *a, file=sys.stderr, flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sites", required=True)
    ap.add_argument("--bam", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--mapq", type=int, default=30)
    ap.add_argument("--bq", type=int, default=20)
    ap.add_argument("--unsorted", action="store_true")
    ap.add_argument("--chunk", type=int, default=400_000)
    a = ap.parse_args()

    S = np.load(a.sites)
    chroms = list(S["chrom"])
    ci = S["ci"].astype(np.int64)
    pos0 = S["pos0"].astype(np.int64)
    OFF = np.int64(1 << 28)  # > longest mouse chromosome
    gkey = ci * OFF + pos0
    assert np.all(np.diff(gkey) > 0), "sites not sorted/unique"
    refc = S["ref"]
    altc = S["alt"]
    n = len(gkey)
    cnt_ref = np.zeros(n, np.int32)
    cnt_alt = np.zeros(n, np.int32)
    cnt_oth = np.zeros(n, np.int32)

    bam = pysam.AlignmentFile(a.bam, "rb", check_sq=False)
    tid2c = {}
    for c in chroms:
        t = bam.get_tid(c)
        if t >= 0:
            tid2c[t] = chroms.index(c)
    if len(tid2c) != len(chroms):
        raise RuntimeError(f"BAM lacks some of {chroms}")

    stats = dict(records=0, used=0, dup=0, lowmapq=0, flag=0, other_chrom=0, bases_tested=0, lowbq=0, mate_overlap=0)
    # chunk buffers
    b_gstart, b_len, b_qoff, b_read = [], [], [], []
    r_excl_s, r_excl_e = [], []
    seqs, quals = [], []
    qtot = 0
    nread = 0

    def flush():
        nonlocal b_gstart, b_len, b_qoff, b_read, r_excl_s, r_excl_e, seqs, quals, qtot, nread
        if not b_gstart:
            return
        gs = np.asarray(b_gstart, np.int64)
        ln = np.asarray(b_len, np.int64)
        qo = np.asarray(b_qoff, np.int64)
        rd = np.asarray(b_read, np.int64)
        es = np.asarray(r_excl_s, np.int64)
        ee = np.asarray(r_excl_e, np.int64)
        sb = np.frombuffer("".join(seqs).encode("ascii"), np.uint8)
        qb = np.frombuffer(b"".join(quals), np.uint8)
        i0 = np.searchsorted(gkey, gs, "left")
        i1 = np.searchsorted(gkey, gs + ln, "left")
        k = i1 - i0
        tot = int(k.sum())
        if tot:
            bi = np.repeat(np.arange(len(gs)), k)
            within = np.arange(tot) - np.repeat(np.cumsum(k) - k, k)
            si = i0[bi] + within
            off = gkey[si] - gs[bi]
            qp = qo[bi] + off
            base = sb[qp]
            q = qb[qp]
            r = rd[bi]
            g = gkey[si]
            keep_q = q >= a.bq
            keep_m = ~((g >= es[r]) & (g < ee[r]))
            stats["lowbq"] += int((~keep_q).sum())
            stats["mate_overlap"] += int((keep_q & ~keep_m).sum())
            keep = keep_q & keep_m
            si = si[keep]
            base = base[keep]
            stats["bases_tested"] += int(keep.sum())
            isr = base == refc[si]
            isa = base == altc[si]
            np.add.at(cnt_ref, si[isr], 1)
            np.add.at(cnt_alt, si[isa], 1)
            np.add.at(cnt_oth, si[~isr & ~isa], 1)
        b_gstart, b_len, b_qoff, b_read, r_excl_s, r_excl_e, seqs, quals = [], [], [], [], [], [], [], []
        qtot = 0
        nread = 0

    last_start = (-1, -1)
    keys = set()
    BADFLAG = 4 | 8 | 256 | 512 | 1024 | 2048
    for r in bam.fetch(until_eof=True):
        stats["records"] += 1
        fl = r.flag
        if fl & BADFLAG or not (fl & 2):
            stats["flag"] += 1
            continue
        t = r.reference_id
        c = tid2c.get(t)
        if c is None:
            stats["other_chrom"] += 1
            continue
        if r.mapping_quality < a.mapq:
            stats["lowmapq"] += 1
            continue
        st = r.reference_start
        if not a.unsorted and (t, st) != last_start:
            keys = set()
            last_start = (t, st)
        key = (t, st, r.next_reference_start, fl & 0xF0)
        if key in keys:
            stats["dup"] += 1
            continue
        keys.add(key)
        seq = r.query_sequence
        if seq is None:
            continue
        stats["used"] += 1
        base_g = c * OFF
        qp = 0
        rp = st
        for op, l in r.cigartuples:
            if op == 0 or op == 7 or op == 8:
                b_gstart.append(base_g + rp)
                b_len.append(l)
                b_qoff.append(qtot + qp)
                b_read.append(nread)
                rp += l
                qp += l
            elif op == 1 or op == 4:
                qp += l
            elif op == 2 or op == 3:
                rp += l
        if fl & 128 and r.next_reference_id == t:  # read 2: skip read-1 span
            ms = r.next_reference_start
            r_excl_s.append(base_g + ms)
            r_excl_e.append(base_g + ms + len(seq))
        else:
            r_excl_s.append(-1)
            r_excl_e.append(-1)
        seqs.append(seq)
        quals.append(r.query_qualities.tobytes())
        qtot += len(seq)
        nread += 1
        if nread >= a.chunk:
            flush()
            if a.unsorted and len(keys) > 20_000_000:
                raise RuntimeError("dedup key set too large for unsorted mode")
        if stats["records"] % 20_000_000 == 0:
            log(a.bam, stats)
    flush()
    nz = np.flatnonzero(cnt_ref + cnt_alt + cnt_oth)
    np.savez_compressed(a.out, idx=nz.astype(np.int32), ref=cnt_ref[nz], alt=cnt_alt[nz], oth=cnt_oth[nz],
                        stats_keys=np.array(list(stats.keys())), stats_vals=np.array(list(stats.values()), np.int64),
                        bam=np.array(a.bam))
    log("done", a.bam, stats, "sites with data", len(nz))


if __name__ == "__main__":
    main()
