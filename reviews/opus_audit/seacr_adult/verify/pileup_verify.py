# research/reviews/opus_audit/seacr_adult/verify/pileup_verify.py
"""Independent verification of the seacr_adult audit (unit W3-01): which fragment class made the adult SEACR files?

Written by the verifier, without reusing the auditor's max_cov, peak sample or library assignment.

Method (differs from the auditor's on every axis that could share an error)
  * Pileups: whole-chromosome difference arrays (np.bincount of fragment starts minus ends, cumulative sum), one
    chromosome and one variant at a time. The auditor used a per-peak event sweep.
  * Peaks: EVERY peak on chr11 and chr19 of each of the 30 sheet files (not a 500-peak random sample), plus every
    autosomal peak for the column-5 MAPQ test.
  * Library assignment: taken from results/readcount_identity.tsv (lab Bowtie 2 input pairs / public spots, same date and
    genotype), which uses no pileup at all. The pileup identity matrix on chr11+chr19 is then a second, separate check.
  * Three observables per peak:
      col5  SEACR max signal  vs max pileup over the column-6 region [rs, re) (open-ended regions: first base only);
      col4  SEACR total signal (AUC) vs sum of pileup over [start, end). SEACR 1.1 sums only threshold-passing blocks of a
            merged feature, so col4 <= sum; equality expected for single-block peaks. This separates dedup from dup even
            where duplicates are rare in the col-5 maximum;
      edge  pileup is zero at start-1 and at end (SEACR blocks are maximal runs of nonzero integer pileup). Separates
            all-fragment from <120 bp calls without using signal height; it cannot separate dup from dedup (same support).
  * Variants: all_dup, all_dedup (one fragment per identical left+span, MACS2 default for BAMPE), lt120_dup,
    lt120_dedup (span < 120, filter_below.awk), q30 (pair-minimum MAPQ >= 30; not a lab variant).
  * All-autosome evaluation uses a second implementation, point_max (coverage evaluated by binary search only at the
    region start and at fragment starts inside the region); on chr11 and chr19 the script stops unless both methods give
    identical values for every peak.
  * MAPQ stratification (SA2): over all autosomal peaks of each file, peaks where MAPQ<30 fragments make up >= 20% of
    the all-fragment maximum. No filter predicts col5/all ~ 1; a MAPQ>=30 filter predicts col5/q30 ~ 1.
  * Exact replication: for four files the auditor's own 500 sampled peaks (peak_level.tsv.gz) are recomputed with this
    code and compared per peak and per variant.

Inputs: sheets /data2/rs_256/workdir/DPA/samplesheets/{K119ub,K27ac,K27me3}samples_instance.csv (Peaks column);
fragments /data2/codex/work/retained/fragments/SRR*.parquet (H2AK119ub, H3K27ac) and
/data2/codex/work/retained/opus/fragments_me3_adult/SRR*.parquet (H3K27me3); chrom sizes from the lab cutruntools mm10.
Run (from this folder, after readcount_identity.py):
  OMP_NUM_THREADS=3 /data2/codex/work/environments/astra/bin/python -I pileup_verify.py > logs/pileup_verify.log 2>&1
"""
import csv
import datetime as dt
import gzip
import os
import sys

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

OUT = os.path.dirname(os.path.abspath(__file__))
SHEETS = "/data2/rs_256/workdir/DPA/samplesheets"
SIZES = "/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.chrom.sizes"
FRAG = {"H2AK119ub": "/data2/codex/work/retained/fragments",
        "H3K27ac": "/data2/codex/work/retained/fragments",
        "H3K27me3": "/data2/codex/work/retained/opus/fragments_me3_adult"}
SHEET_OF = {"H2AK119ub": "K119ubsamples_instance.csv", "H3K27ac": "K27acsamples_instance.csv",
            "H3K27me3": "K27me3samples_instance.csv"}
AUD_PEAKS = "/data2/codex/research/reviews/opus_audit/seacr_adult/results/peak_level.tsv.gz"
EDGE_FILES = {("H3K27ac", "P60ctrl1"), ("H3K27me3", "P60mut2"), ("H2AK119ub", "P51ctrl1"), ("H2AK119ub", "P56ctrl")}
TEST_CHROMS = (11, 19)
VARS = ["all_dup", "all_dedup", "lt120_dup", "lt120_dedup", "q30"]


def stamp(m):
    print(f"[{dt.datetime.now(dt.timezone.utc):%Y-%m-%d %H:%M:%S} UTC] {m}", flush=True)


SIZE = {}
with open(SIZES) as fh:
    for line in fh:
        c, n = line.split()[:2]
        SIZE[c] = int(n)


def read_peaks(path):
    """All rows of a 6-column SEACR file; one row per distinct (chrom, col4, col5, col6) so subtraction pieces count once."""
    df = pd.read_csv(path, sep="\t", header=None, names=["chrom", "start", "end", "c4", "c5", "c6"],
                     dtype={"chrom": str, "start": np.int64, "end": np.int64, "c4": float, "c5": float, "c6": str})
    if df.isna().any().any():
        raise SystemExit(f"{path}: missing values")
    n_rows = len(df)
    pieces = df.groupby(["chrom", "c4", "c5", "c6"]).start.transform("size")
    df["split"] = pieces > 1
    df = df.drop_duplicates(["chrom", "c4", "c5", "c6"]).copy()
    m = df.c6.str.extract(r"^(chr\w+):(\d+)-(\d*)$")
    if m[[0, 1]].isna().any().any() or (m[0] != df.chrom).any():
        raise SystemExit(f"{path}: bad column 6")
    df["rs"] = m[1].astype(np.int64)
    df["open_end"] = m[2] == ""
    df["re"] = np.where(df.open_end, df.rs + 1, pd.to_numeric(m[2], errors="coerce").fillna(-1)).astype(np.int64)
    if (df.re <= df.rs).any() or (df.c5 % 1 != 0).any() or (df.c4 % 1 != 0).any():
        raise SystemExit(f"{path}: invalid region or non-integer signal")
    df["c"] = df.chrom.str.replace("chr", "", regex=False)
    df = df[df.c.str.fullmatch(r"\d+")].copy()
    df["c"] = df.c.astype(int)
    return df.reset_index(drop=True), n_rows


def coverage(left, right, L):
    d = np.bincount(left, minlength=L + 1)
    d -= np.bincount(right, minlength=L + 1)
    np.cumsum(d, out=d)
    if d[-1] != 0 or d.min() < 0:
        raise SystemExit("coverage does not close to zero")
    return d.astype(np.int32)


def interleave(a, b):
    return np.column_stack([a, b]).ravel()


def eval_peaks(cov, pk):
    """Per-peak col6-region max, peak sum, edge flags, for peaks on one chromosome."""
    L = len(cov) - 1
    rs, re = pk.rs.to_numpy(), pk.re.to_numpy()
    st, en = pk.start.to_numpy(), pk.end.to_numpy()
    if re.max() > L or en.max() > L:
        raise SystemExit("peak beyond chromosome end")
    mx = np.maximum.reduceat(cov, interleave(rs, re))[::2].astype(np.int64)
    sm = np.add.reduceat(cov, interleave(st, en), dtype=np.int64)[::2]
    mn = np.minimum.reduceat(cov, interleave(st, en))[::2]
    left0 = np.where(st > 0, cov[np.maximum(st - 1, 0)] == 0, True)
    right0 = cov[en] == 0
    return mx, sm, left0 & right0, mn > 0


def point_max(lefts, rights, rs, re):
    """Second implementation: max coverage over [rs, re) evaluated only where it can change.
    Coverage at x = #(left <= x) - #(right <= x) for half-open fragments; within [rs, re) the maximum is attained at rs
    or at a fragment start inside the region. lefts and rights must each be sorted."""
    a = np.searchsorted(lefts, rs, "left")
    b = np.searchsorted(lefts, re, "left")
    cnt = (b - a).astype(np.int64)
    n = len(rs)
    offs = np.concatenate([[0], np.cumsum(cnt + 1)[:-1]])
    group = np.repeat(np.arange(n), cnt + 1)
    within = np.arange(int((cnt + 1).sum())) - offs[group]
    pos = np.empty(within.size, np.int64)
    pos[within == 0] = rs
    m = within > 0
    pos[m] = lefts[a[group[m]] + within[m] - 1]
    cov = np.searchsorted(lefts, pos, "right") - np.searchsorted(rights, pos, "right")
    return np.maximum.reduceat(cov, offs).astype(np.int64)


def stats(prefix, ref, val):
    ok = val > 0
    r = ref[ok] / val[ok]
    lr = np.log2(r) if ok.any() else np.array([])
    return {f"{prefix}_n": int(len(ref)), f"{prefix}_exact": int((ref == val).sum()),
            f"{prefix}_within10": int((np.abs(val - ref) <= 0.1 * ref).sum()),
            f"{prefix}_median": float(np.median(r)) if ok.any() else np.nan,
            f"{prefix}_sd_log2": float(np.std(lr, ddof=1)) if ok.sum() > 2 else np.nan}


class Lib:
    def __init__(self, path):
        t = pq.read_table(path, columns=["ch", "left", "span", "mapq"])
        ch = t["ch"].to_numpy()
        order = np.argsort(ch, kind="stable")  # do not rely on file order
        self.ch = ch[order]
        self.left = t["left"].to_numpy()[order].astype(np.int64)
        self.span = t["span"].to_numpy()[order].astype(np.int64)
        self.mapq = t["mapq"].to_numpy()[order]
        self.bounds = {c: (np.searchsorted(self.ch, c, "left"), np.searchsorted(self.ch, c, "right")) for c in range(1, 20)}

    def variant(self, c, v):
        a, b = self.bounds[c]
        l, s, q = self.left[a:b], self.span[a:b], self.mapq[a:b]
        if v in ("all_dedup", "lt120_dedup"):
            key = l.astype(np.uint64) * np.uint64(1 << 17) + s.astype(np.uint64)
            _, first = np.unique(key, return_index=True)
            keep = np.zeros(l.size, bool)
            keep[first] = True
        else:
            keep = np.ones(l.size, bool)
        if v.startswith("lt120"):
            keep &= s < 120
        if v == "q30":
            keep &= q >= 30
        return l[keep], l[keep] + s[keep]


def main():
    stamp("start")
    rc = pd.read_csv(f"{OUT}/results/readcount_identity.tsv", sep="\t")
    if rc.count_assigned_run.isna().any():
        raise SystemExit("read-count assignment incomplete")
    aud = pd.read_csv(AUD_PEAKS, sep="\t")
    meta = pd.read_csv("/data2/codex/research/investigations/fragments/results/public_metadata.tsv", sep="\t")
    meta = meta[meta.public_name.str.contains("Late")].drop_duplicates("run_accession")

    ident_rows, var_rows, mapq_rows, rep_rows = [], [], [], []
    peak_out = []
    for mark, sheet in SHEET_OF.items():
        with open(f"{SHEETS}/{sheet}", newline="", encoding="utf-8-sig") as fh:
            srows = list(csv.DictReader(fh))
        files = {}
        for r in srows:
            pk, n_rows = read_peaks(r["Peaks"].strip())
            files[r["SampleID"]] = pk
            stamp(f"{mark} {r['SampleID']}: {n_rows} rows, {len(pk)} distinct autosomal peaks, "
                  f"{int(pk.c.isin(TEST_CHROMS).sum())} on chr11+chr19, {int(pk.split.sum())} split, {int(pk.open_end.sum())} open-ended")
        libs = meta[meta.public_name.str.startswith(mark + "Late")]
        for lb in libs.sort_values("public_name").itertuples(index=False):
            path = f"{FRAG[mark]}/{lb.run_accession}.parquet"
            if not os.path.exists(path):
                raise SystemExit(f"missing {path}")
            lib = Lib(path)
            own = rc[(rc["mark"] == mark) & (rc.count_assigned_run == lb.run_accession)]
            if len(own) != 1:
                raise SystemExit(f"{lb.run_accession}: {len(own)} read-count matches")
            own_sid = own.sid.iloc[0]
            edge = (mark, own_sid) in EDGE_FILES
            # (1) chr11 + chr19: all variants, every same-mark file (identity) and own file (variants)
            acc = {(sid, v): [] for sid in files for v in VARS}
            for c in TEST_CHROMS:
                L = SIZE[f"chr{c}"]
                for v in VARS:
                    cov = coverage(*lib.variant(c, v), L)
                    for sid, pk in files.items():
                        if v != "all_dup" and sid != own_sid:
                            continue
                        sub = pk[pk.c == c]
                        if len(sub) == 0:
                            continue
                        mx, sm, edge_ok, contig = eval_peaks(cov, sub)
                        acc[(sid, v)].append(pd.DataFrame({"chrom": sub.chrom.values, "start": sub.start.values,
                                                           "end": sub.end.values, "c4": sub.c4.values,
                                                           "c5": sub.c5.values, "split": sub.split.values,
                                                           "open_end": sub.open_end.values, "mx": mx, "sm": sm,
                                                           "edge": edge_ok, "contig": contig}))
                    del cov
            for (sid, v), parts in acc.items():
                if not parts:
                    continue
                d = pd.concat(parts, ignore_index=True)
                row = dict(mark=mark, sid=sid, run=lb.run_accession, public=lb.public_name, variant=v,
                           own=(sid == own_sid))
                row.update(stats("c5", d.c5.to_numpy(), d.mx.to_numpy()))
                if v == "all_dup":
                    ident_rows.append(dict(row))
                if sid == own_sid:
                    single = (~d.split) & d.contig  # peaks that are one nonzero run under this variant
                    row.update(stats("c4_all", d.c4.to_numpy(), d.sm.to_numpy()))
                    row.update(stats("c4_single", d.c4[single].to_numpy(), d.sm[single].to_numpy()))
                    nos = ~d.split
                    row["edge_n"] = int(nos.sum())
                    row["edge_both_zero"] = int((d.edge & nos).sum())
                    row["edge_and_contig"] = int((d.edge & d.contig & nos).sum())
                    var_rows.append(row)
                    peak_out.append(d.assign(mark=mark, sid=sid, run=lb.run_accession, variant=v))
            # (2) all autosomes, own file only: all_dup vs q30 at the column-6 region (MAPQ stratification);
            #     edge files also get all five variants for the exact replication of the auditor's sampled peaks
            pk = files[own_sid]
            a_sampl = aud[(aud["mark"] == mark) & (aud.sid == own_sid) & (aud.run == lb.run_accession)] if edge else None
            mres, rres = [], []
            for c in range(1, 20):
                sub = pk[pk.c == c]
                asub = a_sampl[a_sampl.chrom == f"chr{c}"] if edge else None
                vals, rvals = {}, {}
                for v in (VARS if edge else ["all_dup", "q30"]):
                    lft, rgt = lib.variant(c, v)
                    lft, rgt = np.sort(lft), np.sort(rgt)
                    if len(sub):
                        vals[v] = point_max(lft, rgt, sub.rs.to_numpy(), sub.re.to_numpy())
                        if c in TEST_CHROMS and v == "all_dup":
                            # cross-check of the two implementations on the same peaks
                            d0 = acc[(own_sid, "all_dup")]
                            arr = pd.concat(d0, ignore_index=True)
                            arr = arr[arr.chrom == f"chr{c}"].mx.to_numpy()
                            if not np.array_equal(arr, vals[v]):
                                raise SystemExit(f"difference-array and point methods disagree on chr{c}")
                    if edge and len(asub):
                        rvals[v] = point_max(lft, rgt, asub.rs.to_numpy(), asub.re.to_numpy())
                if len(sub):
                    mres.append(pd.DataFrame({"chrom": sub.chrom.values, "rs": sub.rs.values, "re": sub.re.values,
                                              "c5": sub.c5.values, "all": vals["all_dup"], "q30": vals["q30"]}))
                if edge and len(asub):
                    t = asub[["chrom", "rs", "re", "maxsig", "all_dup_reg", "all_dedup_reg", "lt120_dup_reg",
                              "lt120_dedup_reg", "all_dup_q30_reg"]].copy()
                    for v in VARS:
                        t[f"mine_{v}"] = rvals[v]
                    rres.append(t)
            m = pd.concat(mres, ignore_index=True)
            share = np.where(m["all"] > 0, 1 - m.q30 / m["all"].clip(lower=1), 0)
            row = dict(mark=mark, sid=own_sid, run=lb.run_accession, public=lb.public_name, n_peaks=len(m),
                       exact_all=int((m.c5 == m["all"]).sum()), exact_q30=int((m.c5 == m.q30).sum()),
                       peaks_where_all_ne_q30=int((m["all"] != m.q30).sum()),
                       of_those_c5_eq_all=int(((m["all"] != m.q30) & (m.c5 == m["all"])).sum()),
                       of_those_c5_eq_q30=int(((m["all"] != m.q30) & (m.c5 == m.q30)).sum()),
                       mean_rel_diff_all=float(((m["all"] - m.c5) / m.c5).mean()))
            for thr in (0.1, 0.2, 0.3):
                s = m[share >= thr]
                row[f"share{int(thr*100)}_n"] = len(s)
                row[f"share{int(thr*100)}_median_c5_over_all"] = float((s.c5 / s["all"]).median()) if len(s) else np.nan
                row[f"share{int(thr*100)}_median_c5_over_q30"] = float((s.c5 / s.q30.clip(lower=1)).median()) if len(s) else np.nan
                row[f"share{int(thr*100)}_closer_to_all"] = int(((s.c5 - s["all"]).abs() < (s.c5 - s.q30).abs()).sum())
                row[f"share{int(thr*100)}_closer_to_q30"] = int(((s.c5 - s.q30).abs() < (s.c5 - s["all"]).abs()).sum())
            mapq_rows.append(row)
            stamp(f"{lb.public_name} ({lb.run_accession}) = {own_sid}: all-autosome exact all {row['exact_all']}/{len(m)}, "
                  f"q30 {row['exact_q30']}; share>=0.2 n={row['share20_n']} closer all/q30 "
                  f"{row['share20_closer_to_all']}/{row['share20_closer_to_q30']}")
            if edge:
                rr = pd.concat(rres, ignore_index=True)
                aud_col = {"all_dup": "all_dup_reg", "all_dedup": "all_dedup_reg", "lt120_dup": "lt120_dup_reg",
                           "lt120_dedup": "lt120_dedup_reg", "q30": "all_dup_q30_reg"}
                for v in VARS:
                    rep_rows.append(dict(mark=mark, sid=own_sid, run=lb.run_accession, variant=v, n=len(rr),
                                         identical_to_auditor=int((rr[f"mine_{v}"] == rr[aud_col[v]]).sum()),
                                         exact_c5_mine=int((rr[f"mine_{v}"] == rr.maxsig).sum()),
                                         exact_c5_auditor=int((rr[aud_col[v]] == rr.maxsig).sum())))
                rr.assign(mark=mark, sid=own_sid, run=lb.run_accession).to_csv(
                    f"{OUT}/results/replicate_{mark}_{own_sid}.tsv", sep="\t", index=False)
            del lib

    ident = pd.DataFrame(ident_rows)
    ident.to_csv(f"{OUT}/results/identity_chr11_19.tsv", sep="\t", index=False)
    var = pd.DataFrame(var_rows)
    var.to_csv(f"{OUT}/results/variants_chr11_19.tsv", sep="\t", index=False)
    mq = pd.DataFrame(mapq_rows)
    mq.to_csv(f"{OUT}/results/mapq_autosomes.tsv", sep="\t", index=False)
    rep = pd.DataFrame(rep_rows)
    rep.to_csv(f"{OUT}/results/replicate_summary.tsv", sep="\t", index=False)
    with gzip.open(f"{OUT}/results/peaks_chr11_19.tsv.gz", "wt") as fh:
        pd.concat(peak_out).to_csv(fh, sep="\t", index=False)

    pd.set_option("display.width", 260)
    pd.set_option("display.max_columns", 40)
    # identity: per file, best library by SD among all same-mark libraries
    best = []
    for (mark, sid), g in ident.groupby(["mark", "sid"], sort=False):
        g = g.sort_values("c5_sd_log2")
        mine = rc[(rc["mark"] == mark) & (rc.sid == sid)].count_assigned.iloc[0]
        best.append(dict(mark=mark, sid=sid, pileup_best=g.public.iloc[0], sd=g.c5_sd_log2.iloc[0],
                         gap=g.c5_sd_log2.iloc[1] - g.c5_sd_log2.iloc[0], exact=g.c5_exact.iloc[0], n=g.c5_n.iloc[0],
                         readcount=mine, agree=(g.public.iloc[0] == mine)))
    best = pd.DataFrame(best)
    best.to_csv(f"{OUT}/results/identity_best.tsv", sep="\t", index=False)
    print(best.to_string(index=False))
    print(f"pileup identity (chr11+chr19) agrees with read-count map: {int(best.agree.sum())}/{len(best)}; "
          f"SD {best.sd.min():.4f}-{best.sd.max():.4f}; gap {best.gap.min():.3f}-{best.gap.max():.3f}")
    show = ["mark", "sid", "public", "variant", "c5_n", "c5_exact", "c5_within10", "c5_median", "c5_sd_log2",
            "c4_single_n", "c4_single_exact", "c4_single_median", "c4_all_median", "edge_n", "edge_both_zero"]
    print(var[show].to_string(index=False))
    for v in VARS:
        g = var[var.variant == v]
        print(f"{v}: c5 exact {g.c5_exact.min()}-{g.c5_exact.max()} (fraction {(g.c5_exact/g.c5_n).min():.3f}-"
              f"{(g.c5_exact/g.c5_n).max():.3f}); within10 frac {(g.c5_within10/g.c5_n).min():.3f}-"
              f"{(g.c5_within10/g.c5_n).max():.3f}; c5 median {g.c5_median.min():.3f}-{g.c5_median.max():.3f}; "
              f"c4 single-block median {g.c4_single_median.min():.3f}-{g.c4_single_median.max():.3f}; "
              f"edge both-zero frac {(g.edge_both_zero/g.edge_n).min():.3f}-{(g.edge_both_zero/g.edge_n).max():.3f}")
    print(mq.to_string(index=False))
    print(rep.to_string(index=False))
    stamp("done")


if __name__ == "__main__":
    sys.exit(main())
