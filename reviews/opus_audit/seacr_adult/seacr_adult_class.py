# research/reviews/opus_audit/seacr_adult/seacr_adult_class.py
"""Which fragment class produced the adult H2AK119ub, H3K27ac and H3K27me3 SEACR peak files?

Unit W3-01 (seacr_adult) of the Opus closing audit. Read only on lab data.

Background
----------
The lab's aligned.aug10/integrated.step2.sh calls SEACR 1.1 ("0.01 non stringent") on four MACS2 raw
fragment pileups (-f BAMPE -B, no --SPMR):
  seacr.aug12                 fragments < 120 bp (filter_below.awk keeps TLEN^2 < 120^2), --keep-dup all
  seacr.aug12.dedup           fragments < 120 bp, MACS2 default keep-dup (one per identical fragment)
  seacr.aug12.all.frag        all proper pairs, --keep-dup all
  seacr.aug12.all.frag.dedup  all proper pairs, MACS2 default keep-dup
SEACR column 5 is the maximum of that integer pileup inside the peak; column 6 is the region holding it.
The adult lab BAMs are not on EC2, so the pileups are recomputed from the realigned public FASTQs
(Astra's work/retained/fragments/SRR*.parquet for H2AK119ub and H3K27ac; work/retained/polycomb/fragments
for H3K27me3, byte-identical to work/retained/opus/fragments_me3_adult plus the eighth library SRR37101551).
Those parquets hold every primary proper autosomal pair (outer endpoints, pair-minimum MAPQ), duplicates
kept and no MAPQ filter, aligned with Bowtie 2.5.4 to the lab mm10 index after fastp (the lab used
Trimmomatic and Bowtie 2.4.2). Exact equality is therefore possible but not guaranteed.

Variants computed per sampled peak, at the column-6 max region (primary) and over [start, end) (secondary):
  all_dup     all fragments, duplicates kept         (seacr.aug12.all.frag)
  all_dedup   all fragments, one per (chrom, left, span)    (seacr.aug12.all.frag.dedup)
  lt120_dup   span < 120, duplicates kept            (seacr.aug12)
  lt120_dedup span < 120, one per (chrom, left, span)     (seacr.aug12.dedup)
  all_dup_q30 all fragments with pair MAPQ >= 30 (sensitivity only; the lab applied no MAPQ filter)

Library identity
----------------
Same-date, same-genotype replicates cannot be told apart from metadata alone, so every peak file is scored
against every realigned library of the same mark. Identity score = SD of log2(col5 / pileup) across the
sampled peaks (pileup > 0), minimised over variants. The assigned library is the argmin; the report checks
that it has the expected collection date and genotype and gives the gap to the runner-up.

Decision rule (fixed before running)
------------------------------------
For the assigned library, a peak file is attributed to variant V if, at the column-6 region,
  (1) V has the largest fraction of exact matches (pileup == col5) among the four lab variants,
  (2) V's median col5/pileup ratio lies in [0.9, 1.1], and
  (3) V has the smallest SD of log2(col5/pileup) among the four lab variants.
If no variant satisfies all three, the file is reported as unresolved. The MAPQ>=30 variant is reported
but not eligible (no lab script applies a MAPQ filter before SEACR).

Code calibration: the same pileup function is applied to fragments read directly from the two P12
H2AK119ub lab BAMs already tested in coverage_matrix/seacr_class_test.py (297/300 exact for all fragments),
to show the implementation reproduces that result.

Run (from this folder):
  /data2/codex/work/environments/astra/bin/python -I seacr_adult_class.py > logs/seacr_adult_class.log 2>&1
Outputs: results/peak_level.tsv.gz, results/identity.tsv, results/class_summary.tsv, results/library_checks.tsv
"""
import csv
import datetime as dt
import gzip
import hashlib
import os
import sys

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pysam

pa.set_cpu_count(3)
pa.set_io_thread_count(3)

OUT = os.path.dirname(os.path.abspath(__file__))
SHEETS = "/data2/rs_256/workdir/DPA/samplesheets"
META = "/data2/codex/research/investigations/fragments/results/public_metadata.tsv"
FRAG_DIRS = {
    "H2AK119ub": "/data2/codex/work/retained/fragments",
    "H3K27ac": "/data2/codex/work/retained/fragments",
    "H3K27me3": "/data2/codex/work/retained/polycomb/fragments",
}
SHEET_OF = {"H2AK119ub": "K119ubsamples_instance.csv", "H3K27ac": "K27acsamples_instance.csv",
            "H3K27me3": "K27me3samples_instance.csv"}
N_PEAKS = 500
VARIANTS = ["all_dup", "all_dedup", "lt120_dup", "lt120_dedup", "all_dup_q30"]
LAB_VARIANTS = VARIANTS[:4]
CHROMS = {f"chr{i}": i for i in range(1, 20)}


def stamp(msg):
    print(f"[{dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%d %H:%M:%S')} UTC] {msg}", flush=True)


def read_sheet(mark):
    with open(f"{SHEETS}/{SHEET_OF[mark]}", newline="", encoding="utf-8-sig") as fh:
        rows = [{k: (v or "").strip() for k, v in r.items()} for r in csv.DictReader(fh)]
    if not rows:
        raise SystemExit(f"empty sheet {mark}")
    return rows


def lab_date(peak_path):
    """Collection date from the lab file prefix: 230927_, 240103_, 240725-, 240812-, 250401_, 250514_."""
    b = os.path.basename(peak_path)
    d = b[:6]
    if not d.isdigit():
        raise SystemExit(f"cannot parse date from {b}")
    return f"20{d[:2]}-{d[2:4]}-{d[4:6]}"


def load_peaks(path, seed_text):
    rows = []
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) != 6:
                raise SystemExit(f"{path}: expected 6 columns, got {len(f)}: {line[:80]}")
            rows.append(f)
    df = pd.DataFrame(rows, columns=["chrom", "start", "end", "auc", "maxsig", "maxreg"])
    df["start"] = df.start.astype(np.int64)
    df["end"] = df.end.astype(np.int64)
    df["auc"] = df.auc.astype(float)
    df["maxsig"] = df.maxsig.astype(float)
    n_all = len(df)
    # bedtools subtract splits peaks and copies columns 4-6 onto each piece
    df["n_pieces"] = df.groupby(["chrom", "auc", "maxsig", "maxreg"]).start.transform("size")
    df = df.drop_duplicates(["chrom", "auc", "maxsig", "maxreg"]).copy()
    # SEACR 1.1 sometimes writes the max region without an end ("chr1:15288018-"); then use its first base
    reg = df.maxreg.str.extract(r"^(chr[^:]+):(\d+)-(\d*)$")
    if reg[[0, 1]].isna().any().any():
        raise SystemExit(f"{path}: unparsable column 6")
    if (reg[0] != df.chrom).any():
        raise SystemExit(f"{path}: column-6 chromosome differs from column 1")
    df["rs"] = reg[1].astype(np.int64)
    df["open_end"] = reg[2] == ""
    df["re"] = np.where(df.open_end, df.rs + 1, pd.to_numeric(reg[2], errors="coerce").fillna(0)).astype(np.int64)
    if (df.re <= df.rs).any():
        raise SystemExit(f"{path}: empty column-6 region")
    if (df.maxsig != np.round(df.maxsig)).any():
        raise SystemExit(f"{path}: non-integer column 5")
    df = df[df.chrom.isin(CHROMS)]
    n_auto = len(df)
    seed = int(hashlib.sha256(seed_text.encode()).hexdigest()[:8], 16)
    samp = df.sample(n=min(N_PEAKS, len(df)), random_state=seed).sort_values(["chrom", "start"])
    return samp, n_all, n_auto


class Library:
    """Fragments of one library, by chromosome, sorted by left, with variant masks."""

    def __init__(self, path):
        pf = pq.ParquetFile(path)
        t = pf.read(columns=["ch", "left", "span", "mapq"])
        ch = t["ch"].to_numpy()
        left = t["left"].to_numpy().astype(np.int64)
        span = t["span"].to_numpy().astype(np.int64)
        mapq = t["mapq"].to_numpy()
        self.n = len(ch)
        self.mapq_lt30 = int((mapq < 30).sum())
        self.mapq0 = int((mapq == 0).sum())
        self.lt120 = int((span < 120).sum())
        self.sorted_input = bool(np.all((np.diff(ch.astype(np.int16)) > 0) |
                                        ((np.diff(ch.astype(np.int16)) == 0) & (np.diff(left) >= 0))))
        self.by = {}
        n_dup = 0
        for c in range(1, 20):
            idx = np.flatnonzero(ch == c)
            if idx.size == 0:
                continue
            l, s, q = left[idx], span[idx], mapq[idx]
            o = np.argsort(l, kind="stable")
            l, s, q = l[o], s[o], q[o]
            key = (l.astype(np.uint64) << np.uint64(16)) | s.astype(np.uint64)
            _, first = np.unique(key, return_index=True)
            uniq = np.zeros(l.size, bool)
            uniq[first] = True
            n_dup += int(l.size - first.size)
            small = s < 120
            self.by[c] = dict(left=l, right=l + s, maxspan=int(s.max()), masks={
                "all_dup": np.ones(l.size, bool), "all_dedup": uniq, "lt120_dup": small,
                "lt120_dedup": small & uniq, "all_dup_q30": q >= 30})
        self.dup_fraction = n_dup / self.n


def max_cov(left, right, s, e):
    """Maximum fragment coverage over [s, e) for half-open fragments [left, right)."""
    keep = (left < e) & (right > s)
    if not keep.any():
        return 0
    a = np.clip(left[keep], s, e)
    b = np.clip(right[keep], s, e)
    pos = np.concatenate([a, b])
    val = np.concatenate([np.ones(a.size, np.int64), -np.ones(b.size, np.int64)])
    o = np.lexsort((val, pos))  # at equal position, ends (-1) before starts (+1)
    return int(np.cumsum(val[o]).max())


def auc(left, right, s, e):
    keep = (left < e) & (right > s)
    return int((np.clip(right[keep], s, e) - np.clip(left[keep], s, e)).sum())


def pileups(lib, peaks):
    out = {f"{v}_{w}": np.zeros(len(peaks), np.int64) for v in VARIANTS for w in ("reg", "peak")}
    out["auc_all_dup"] = np.zeros(len(peaks), np.int64)
    for i, p in enumerate(peaks.itertuples(index=False)):
        c = CHROMS[p.chrom]
        if c not in lib.by:
            continue
        d = lib.by[c]
        lo, hi = min(p.start, p.rs), max(p.end, p.re)
        a = np.searchsorted(d["left"], lo - d["maxspan"], "left")
        b = np.searchsorted(d["left"], hi, "left")
        L, R = d["left"][a:b], d["right"][a:b]
        for v in VARIANTS:
            m = d["masks"][v][a:b]
            out[f"{v}_reg"][i] = max_cov(L[m], R[m], p.rs, p.re)
            out[f"{v}_peak"][i] = max_cov(L[m], R[m], p.start, p.end)
        out["auc_all_dup"][i] = auc(L, R, p.start, p.end)
    return out


def summarise(col5, pile):
    ok = pile > 0
    r = col5[ok] / pile[ok]
    lr = np.log2(r)
    return dict(n=int(len(col5)), n_pos=int(ok.sum()), exact=int((pile == col5).sum()),
                within10=int((np.abs(pile - col5) <= 0.1 * col5).sum()),
                median_ratio=float(np.median(r)) if ok.any() else np.nan,
                sd_log2=float(np.std(lr, ddof=1)) if ok.sum() > 2 else np.nan)


def calibration():
    """Apply max_cov to fragments read straight from two P12 lab BAMs (known all-fragment files)."""
    rows = []
    with open(f"{SHEETS}/P12_K119ubsamples_instance.csv", newline="", encoding="utf-8-sig") as fh:
        sheet = {r["SampleID"]: r for r in csv.DictReader(fh)}
    for sid in ("ctrl1", "mut3"):
        r = sheet[sid]
        peaks, _, _ = load_peaks(r["Peaks"].strip(), "calib" + sid)
        peaks = peaks.head(300)
        bam = pysam.AlignmentFile(r["bamReads"].strip(), threads=2)
        res = {v: [] for v in ("all_dup", "lt120_dup")}
        col5 = peaks.maxsig.to_numpy()
        for p in peaks.itertuples(index=False):
            L, S = [], []
            for rd in bam.fetch(p.chrom, max(0, min(p.start, p.rs) - 1000), max(p.end, p.re)):
                if rd.is_unmapped or rd.mate_is_unmapped or not rd.is_proper_pair or rd.template_length <= 0:
                    continue
                L.append(rd.reference_start)
                S.append(rd.template_length)
            L = np.asarray(L, np.int64)
            S = np.asarray(S, np.int64)
            res["all_dup"].append(max_cov(L, L + S, p.rs, p.re))
            m = S < 120
            res["lt120_dup"].append(max_cov(L[m], L[m] + S[m], p.rs, p.re))
        bam.close()
        for v in res:
            s = summarise(col5, np.asarray(res[v]))
            rows.append(dict(sample=f"P12_H2AK119ub_{sid}", variant=v, **s))
            stamp(f"CALIBRATION\tP12 {sid}\t{v}\t{s}")
    return pd.DataFrame(rows)


def main():
    stamp("start")
    os.makedirs(f"{OUT}/results", exist_ok=True)
    calib = calibration()
    calib.to_csv(f"{OUT}/results/calibration.tsv", sep="\t", index=False)

    meta = pd.read_csv(META, sep="\t")
    meta = meta[meta.public_name.str.contains("Late")].drop_duplicates("run_accession")
    peak_rows, ident_rows, lib_rows = [], [], []
    for mark in ("H2AK119ub", "H3K27ac", "H3K27me3"):
        sheet = read_sheet(mark)
        stamp(f"{mark}: {len(sheet)} sheet rows")
        files = []
        for r in sheet:
            peaks, n_all, n_auto = load_peaks(r["Peaks"], mark + r["SampleID"])
            files.append(dict(sid=r["SampleID"], cond=r["Condition"], date=lab_date(r["Peaks"]),
                              peak_file=os.path.basename(r["Peaks"]), peaks=peaks, n_all=n_all, n_auto=n_auto,
                              n_split=int((peaks.n_pieces > 1).sum())))
        libs = meta[meta.public_name.str.startswith(mark + "Late")]
        for lb in libs.itertuples(index=False):
            path = f"{FRAG_DIRS[mark]}/{lb.run_accession}.parquet"
            if not os.path.exists(path):
                raise SystemExit(f"missing fragment parquet {path}")
            lib = Library(path)
            geno = "mut" if "Mut" in lb.public_name else "ctrl"
            lib_rows.append(dict(mark=mark, run=lb.run_accession, public_name=lb.public_name, date=lb.collection_date,
                                 spots=lb.spots, fragments=lib.n, fragments_per_spot=lib.n / lb.spots,
                                 sorted_input=lib.sorted_input, mapq_lt30=lib.mapq_lt30, mapq0=lib.mapq0,
                                 lt120_fraction=lib.lt120 / lib.n, dup_fraction=lib.dup_fraction, path=path))
            stamp(f"loaded {lb.public_name} {lb.run_accession}: {lib.n} fragments, dup {lib.dup_fraction:.3f}, "
                  f"mapq<30 {lib.mapq_lt30}, sorted {lib.sorted_input}")
            for f in files:
                pl = pileups(lib, f["peaks"])
                col5 = f["peaks"].maxsig.to_numpy()
                for v in VARIANTS:
                    for w in ("reg", "peak"):
                        s = summarise(col5, pl[f"{v}_{w}"])
                        ident_rows.append(dict(mark=mark, sid=f["sid"], cond=f["cond"], lab_date=f["date"],
                                               peak_file=f["peak_file"], run=lb.run_accession,
                                               public_name=lb.public_name, lib_genotype=geno,
                                               lib_date=lb.collection_date, variant=v, where=w, **s))
                pk = f["peaks"].reset_index(drop=True)
                d = pd.DataFrame({k: v for k, v in pl.items()})
                d.insert(0, "run", lb.run_accession)
                d.insert(0, "sid", f["sid"])
                d.insert(0, "mark", mark)
                peak_rows.append(pd.concat([pk[["chrom", "start", "end", "rs", "re", "auc", "maxsig", "n_pieces", "open_end"]], d],
                                           axis=1))
            del lib
        for f in files:
            stamp(f"{mark} {f['sid']}: {f['n_all']} rows, {f['n_auto']} autosomal unique peaks, "
                  f"sampled {len(f['peaks'])}, split {f['n_split']}")
    ident = pd.DataFrame(ident_rows)
    ident.to_csv(f"{OUT}/results/identity.tsv", sep="\t", index=False)
    pd.DataFrame(lib_rows).to_csv(f"{OUT}/results/library_checks.tsv", sep="\t", index=False)
    with gzip.open(f"{OUT}/results/peak_level.tsv.gz", "wt") as fh:
        pd.concat(peak_rows).to_csv(fh, sep="\t", index=False)

    # assignment and verdict
    reg = ident[(ident["where"] == "reg") & ident.variant.isin(LAB_VARIANTS)]
    summ = []
    for (mark, sid), g in reg.groupby(["mark", "sid"], sort=False):
        best_per_lib = g.groupby("run").sd_log2.min().sort_values()
        run = best_per_lib.index[0]
        gap = best_per_lib.iloc[1] - best_per_lib.iloc[0] if len(best_per_lib) > 1 else np.nan
        a = g[g.run == run].set_index("variant")
        top_exact = a.exact.idxmax()
        top_sd = a.sd_log2.idxmin()
        ok = [v for v in LAB_VARIANTS if v == top_exact and v == top_sd and 0.9 <= a.loc[v, "median_ratio"] <= 1.1]
        q30 = ident[(ident.mark == mark) & (ident.sid == sid) & (ident.run == run) & (ident["where"] == "reg") &
                    (ident.variant == "all_dup_q30")].iloc[0]
        peakw = ident[(ident.mark == mark) & (ident.sid == sid) & (ident.run == run) & (ident["where"] == "peak") &
                      (ident.variant == "all_dup")].iloc[0]
        row = dict(mark=mark, sid=sid, cond=a.cond.iloc[0], lab_date=a.lab_date.iloc[0], peak_file=a.peak_file.iloc[0],
                   assigned_run=run, assigned_public=a.public_name.iloc[0],
                   date_matches=a.lib_date.iloc[0] == a.lab_date.iloc[0],
                   genotype_matches=a.lib_genotype.iloc[0] == a.cond.iloc[0],
                   identity_sd=best_per_lib.iloc[0], runner_up_gap=gap, n=int(a.n.iloc[0]),
                   verdict=ok[0] if ok else "unresolved")
        for v in LAB_VARIANTS:
            row[f"{v}_exact"] = int(a.loc[v, "exact"])
            row[f"{v}_median"] = a.loc[v, "median_ratio"]
            row[f"{v}_sd"] = a.loc[v, "sd_log2"]
        row["q30_exact"] = int(q30.exact)
        row["q30_median"] = q30.median_ratio
        row["peakwide_all_dup_exact"] = int(peakw.exact)
        summ.append(row)
    summ = pd.DataFrame(summ)
    summ.to_csv(f"{OUT}/results/class_summary.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(summ.to_string(index=False), flush=True)
    stamp("done")


if __name__ == "__main__":
    sys.exit(main())
