# research/reviews/opus_audit/genotype_sweep_dna_hic_rna/code/hic_retention.py
"""Bap1 floxed-core retention in the 12 Hi-C replicate libraries (adult 250402, P13 250831).

Input: Juicer .hic replicate maps in /data2/rs_256/hic/GENOVA/hic/{adult_reps,P13_reps}/
(ctrl_M1-3, mut_M1-3), observed counts, no normalization, 1 kb resolution (hicstraw 1.3.1).
The MAPQ filter applied when these .hic files were built is not recorded here.

Coverage proxy: for each 1 kb bin, the number of contact ends whose partner lies on the
same chromosome within +/- 10 Mb of the block and outside the 25 kb block itself (so
self-ligation / dangling-end pairs and contacts between core and flank are not counted).
Block geometry (Bap1: block start 31,243,000):
  flank  bins [B, B+10 kb) and [B+15 kb, B+25 kb)   = 31,243,000-31,253,000, 31,258,000-31,268,000
  gap    bins [B+10, B+11 kb) and [B+14, B+15 kb)   (loxP-bearing introns 5 and 12; excluded)
  core   bins [B+11 kb, B+14 kb)                     = 31,254,000-31,257,000 (exon 6 to just
         past exon 12; the last 209 bp of the third bin are intron 12)
Null: random autosomal blocks with the same geometry (1 kb aligned, no N in the block, not
near Bap1 or the Math1-Cre windows), calibrated as in common.py.
"""
import argparse
import os
import sys
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import hicstraw  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as C  # noqa: E402

HIC = {"adult": Path("/data2/rs_256/hic/GENOVA/hic/adult_reps"),
       "P13": Path("/data2/rs_256/hic/GENOVA/hic/P13_reps")}
LIBS = ["ctrl_M1", "ctrl_M2", "ctrl_M3", "mut_M1", "mut_M2", "mut_M3"]
RES = 1000
BAP_B = 31243000
PARTNER = 10_000_000
FASTA = "/data2/codex/work/reference_data/mm10.fa"


class Fasta:
    """Minimal indexed FASTA reader (mariner_env has no pysam)."""
    def __init__(self, path):
        self.fh = open(path, "rb")
        self.fai = pd.read_csv(path + ".fai", sep="\t", header=None, index_col=0)

    def fetch(self, chrom, s, e):
        length, offset, lb, lw = self.fai.loc[chrom, [1, 2, 3, 4]].astype(int)
        first = offset + (s // lb) * lw + s % lb
        last = offset + ((e - 1) // lb) * lw + (e - 1) % lb
        self.fh.seek(first)
        raw = self.fh.read(last - first + 1).replace(b"\n", b"").decode()
        assert len(raw) == e - s
        return raw


def block_bins(B):
    return {"flank": list(range(B, B + 10000, RES)) + list(range(B + 15000, B + 25000, RES)),
            "core": list(range(B + 11000, B + 14000, RES))}


def bin_ends(mzd, chrom_len, B):
    lo, hi = B, B + 25000
    s, e = max(0, lo - PARTNER), min(chrom_len, hi + PARTNER)
    tot = np.zeros(25)
    recs = mzd.getRecords(lo, hi - 1, s, e - 1)
    for r in recs:
        x, y, v = r.binX, r.binY, r.counts
        if np.isnan(v):
            continue
        for a, b in ((x, y), (y, x)):
            if lo <= a < hi and s <= b < e and not (lo <= b < hi):
                tot[(a - lo) // RES] += v
            if x == y:
                break
    return tot


def counts_for(tot, B):
    bb = block_bins(B)
    idx = lambda bins: [(b - B) // RES for b in bins]  # noqa: E731
    return float(tot[idx(bb["core"])].sum()), float(tot[idx(bb["flank"])].sum()), tot


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--n-null", type=int, default=300)
    p.add_argument("--seed", type=int, default=20261219)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    fa = Fasta(FASTA)
    fai = pd.read_csv(FASTA + ".fai", sep="\t", header=None, index_col=0)
    cand = C.random_loci(fai, a.n_null * 3, a.seed + 7)
    loci = [("Bap1", "chr14", BAP_B)]
    for r in cand.itertuples():
        B = (r.span_start // RES) * RES
        if "N" in fa.fetch(r.chrom, B, B + 25000).upper():
            continue
        loci.append((f"{r.chrom}:{B}", r.chrom, B))
        if len(loci) == a.n_null + 1:
            break
    rows, bins_out = [], []
    for stage, d in HIC.items():
        for lib in LIBS:
            f = d / f"{lib}.hic"
            h = hicstraw.HiCFile(str(f))
            assert RES in h.getResolutions(), (f, h.getResolutions())
            lens = {c.name: c.length for c in h.getChromosomes()}
            cache = {}
            for k, (locus, chrom, B) in enumerate(loci):
                if chrom not in cache:
                    cache[chrom] = h.getMatrixZoomData(chrom, chrom, "observed", "NONE", "BP", RES)
                tot = bin_ends(cache[chrom], lens[chrom], B)
                core, flank, _ = counts_for(tot, B)
                rows.append({"stage": stage, "library": lib, "condition": "control" if lib.startswith("ctrl") else "mutant",
                             "locus": locus, "core": core, "flank": flank,
                             "core_bins_nonzero": int((tot[11:14] > 0).sum()),
                             "flank_bins_nonzero": int((np.r_[tot[0:10], tot[15:25]] > 0).sum())})
                if locus == "Bap1":
                    for i, v in enumerate(tot):
                        bins_out.append({"stage": stage, "library": lib, "bin_start": B + i * RES, "ends": v})
            print(f"{stage} {lib} done", flush=True)
    cnt = pd.DataFrame(rows)
    cnt.to_csv(a.out / "hic_counts.tsv.gz", sep="\t", index=False)
    pd.DataFrame(bins_out).to_csv(a.out / "hic_bap1_bins.tsv", sep="\t", index=False)

    res = []
    for stage, g in cnt.groupby("stage"):
        # null loci must have every core and flank bin covered in every library
        ok = g.groupby("locus").apply(lambda x: (x.core_bins_nonzero.min() == 3) and (x.flank_bins_nonzero.min() == 20))
        g = g[g.locus.isin(ok[ok].index) | (g.locus == "Bap1")]
        ctrl = sorted(g.loc[g.condition == "control", "library"].unique())

        def ref(lib):
            return [x for x in ctrl if x != lib]

        lr = C.retention_table(g, ref)
        null = lr[lr.locus != "Bap1"]
        phi, tau2, dn = C.calibrate(null)
        med = dn.groupby("library")["med"].first()
        q = dn.assign(c=dn.logret - dn.med).groupby("library")["c"].quantile([0.025, 0.975]).unstack()
        b = lr[lr.locus == "Bap1"].set_index("library")
        gb = g[g.locus == "Bap1"].set_index("library")
        mut, ctl = gb[gb.condition == "mutant"], gb[gb.condition == "control"]
        rho_mut = (mut.core.sum() / mut.flank.sum()) / (ctl.core.sum() / ctl.flank.sum())
        print(f"{stage}: phi={phi:.2f} tau={np.sqrt(tau2):.3f} n_null={null.locus.nunique()} "
              f"pooled labelled-mutant retention {rho_mut:.3f}", flush=True)
        for lib in b.index:
            rho = float(np.exp(b.loc[lib, "logret"]))
            lo, hi, se = C.interval(rho, b.loc[lib, "V"], phi, tau2)
            keep, excl = C.scenario_check(rho, se, rho_mut)
            rref = ref(lib)
            res.append({"assay": "HiC", "stage": stage, "library": lib, "label": gb.loc[lib, "condition"],
                        "core": gb.loc[lib, "core"], "flank": gb.loc[lib, "flank"],
                        "ref_core": gb.loc[rref, "core"].sum(), "ref_flank": gb.loc[rref, "flank"].sum(),
                        "retention": rho, "ret_lo": lo, "ret_hi": hi, "se_log": se,
                        "null_median_log": float(med[lib]), "null_q025": float(q.loc[lib, 0.025]),
                        "null_q975": float(q.loc[lib, 0.975]), "phi": phi, "tau": float(np.sqrt(tau2)),
                        "pooled_labelled_mut_retention": rho_mut,
                        "scenarios_not_excluded": keep, "scenarios_excluded": excl})
    out = pd.DataFrame(res)
    out.to_csv(a.out / "hic_retention.tsv", sep="\t", index=False, float_format="%.4g")
    pd.set_option("display.width", 250)
    print(out[["stage", "library", "label", "core", "flank", "retention", "ret_lo", "ret_hi",
               "null_median_log", "scenarios_not_excluded"]].to_string(index=False, float_format=lambda x: f"{x:.3f}"))


if __name__ == "__main__":
    main()
