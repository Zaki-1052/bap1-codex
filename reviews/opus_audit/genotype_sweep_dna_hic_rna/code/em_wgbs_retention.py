# research/reviews/opus_audit/genotype_sweep_dna_hic_rna/code/em_wgbs_retention.py
"""Bap1 floxed-core retention in the deep adult EM-seq pools and the four pilot animals.

(a) Deep EM-seq, 8 pools (3 mice each, same 24 mice as adult evoC). The genome-wide CpG and
    CH methylKit files are on Expanse only; on EC2 the finest per-pool coverage is the lab's
    sub-gene feature table repos/emseq-repo/results/02b_features/<pool>_feature_mch.tsv
    (scripts/02b_mch_aggregate_features.R: sum of methylKit CH-site coverage over GENCODE
    exon and intron intervals of each protein-coding gene). Bap1 windows here are within the
    gene, by coordinates (the table's exon numbering follows another transcript model):
      core  = Exon/Intron rows wholly inside [31254032, 31256791)  -> 31254032-31256538
      flank = Exon/Intron rows wholly outside [31253575, 31257289) (introns 5 and 12, which
              hold the loxP sites, and rows straddling them are dropped)
    Null: the same geometry placed at random positions inside other autosomal genes whose
    Exon/Intron rows tile without overlap.
(b) Pilot WGBS (Bismark .cov.gz, single mice 3139, 3200 control; 3201, 3391 mutant): summed
    methylated+unmethylated calls per CpG strand position over the common.py windows.
(c) Pilot EM-seq (single mice, same four): only the lab's non-CG fraction BigWigs exist on
    EC2. Each observed CH position marks >= 1 read. Depth proxy d = -ln(1 - observed/eligible)
    with eligible CH positions counted in unmasked mm10 (C not followed by G on the + strand,
    G not preceded by C for the - strand).
Calibration of (b) and (c) uses random autosomal loci with the common.py geometry.
"""
import argparse
import gzip
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig
import pysam

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as C  # noqa: E402

FEAT = Path("/data2/codex/repos/emseq-repo/results/02b_features")
EM_POOLS = ["ctrl_M1", "ctrl_M2", "ctrl_F1", "ctrl_F2", "mut_M1", "mut_M2", "mut_F1", "mut_F2"]
WGBS = Path("/data2/codex/repos/mariner_hi-c/biomodal/qc-compare/wgbs/bismark/methylation_calls/methylation_coverage")
WGBS_FILES = {m: WGBS / f"Bap1_Math1_{m.split('_')[0]}_{m.split('_')[1]}_1_val_1_bismark_bt2_pe.deduplicated.bismark.cov.gz"
              for m in ["ctrl_3139", "ctrl_3200", "mut_3201", "mut_3391"]}
EMP = Path("/data2/codex/repos/sdsc/noncg_bigwigs/bigwigs/emseq")
FASTA = "/data2/codex/work/reference_data/mm10.fa"

# within-gene geometry relative to the core start x (Bap1: x = 31254032)
X0 = 31254032
G_CORE = (0, 31256791 - X0)
G_EXCL = (31253575 - X0, 31257289 - X0)
G_LEFT = (31251449 - X0, G_EXCL[0])
G_RIGHT = (G_EXCL[1], 31259944 - X0)


def deep_em(out):
    frames = []
    for pool in EM_POOLS:
        f = FEAT / f"{pool}_feature_mch.tsv"
        d = pd.read_csv(f, sep="\t", usecols=["gene_name", "feature_type", "chr", "start", "end", "total_coverage"])
        d = d[d.feature_type.isin(["Exon", "Intron"])].drop_duplicates(["gene_name", "chr", "start", "end"])
        d["pool"] = pool
        frames.append(d)
    d = pd.concat(frames)
    wide = d.pivot_table(index=["gene_name", "chr", "start", "end"], columns="pool",
                         values="total_coverage", aggfunc="sum").reset_index()
    wide = wide.dropna(subset=EM_POOLS)
    bap = wide[(wide.gene_name == "Bap1")].sort_values("start")
    wide.loc[wide.gene_name == "Bap1"].to_csv(out / "em_bap1_features.tsv", sep="\t", index=False)

    def sums(g, x):
        s, e = g.start.to_numpy(), g.end.to_numpy()
        core = (s >= x + G_CORE[0]) & (e <= x + G_CORE[1])
        left = (s >= x + G_LEFT[0]) & (e <= x + G_LEFT[1])
        right = (s >= x + G_RIGHT[0]) & (e <= x + G_RIGHT[1])
        return core, left | right, int(core.sum()), int(left.sum()), int(right.sum())

    core, flank, nc, nl, nr = sums(bap, X0)
    print(f"deep EM Bap1 features: core {nc}, left {nl}, right {nr}", flush=True)
    rows = [{"locus": "Bap1", "pool": p, "core": float(bap.loc[core, p].sum()), "flank": float(bap.loc[flank, p].sum())}
            for p in EM_POOLS]
    rng = np.random.default_rng(20261219)
    excl = C.EXCLUDE
    n_ok = 0
    for gene, g in wide.groupby("gene_name"):
        if gene == "Bap1" or g.chr.iloc[0] not in C.AUTOSOMES:
            continue
        g = g.sort_values("start")
        if g.chr.nunique() != 1 or (g.start.to_numpy()[1:] < g.end.to_numpy()[:-1]).any():
            continue    # overlapping rows: skip to avoid double counting
        lo, hi = g.start.min() - G_LEFT[0], g.end.max() - G_RIGHT[1]
        if hi <= lo:
            continue
        x = int(rng.integers(lo, hi + 1))
        chrom = g.chr.iloc[0]
        if any(chrom == ec and x + G_LEFT[0] < ee and x + G_RIGHT[1] > es for ec, es, ee in excl):
            continue
        c, f, nc_, nl_, nr_ = sums(g, x)
        if nc_ < 3 or nl_ < 2 or nr_ < 2:
            continue
        n_ok += 1
        for p in EM_POOLS:
            rows.append({"locus": f"{gene}@{x}", "pool": p, "core": float(g.loc[c, p].sum()),
                         "flank": float(g.loc[f, p].sum())})
    print(f"deep EM null genes {n_ok}", flush=True)
    cnt = pd.DataFrame(rows).rename(columns={"pool": "library"})
    cnt["condition"] = np.where(cnt.library.str.startswith("ctrl"), "control", "mutant")
    cnt["stage"] = "adult"
    cnt.to_csv(out / "em_deep_counts.tsv.gz", sep="\t", index=False)
    return cnt


def eligible_ch(seq):
    """CH positions on both strands: C not followed by G, plus G not preceded by C."""
    s = np.frombuffer(seq.upper().encode(), dtype="S1")
    isc, isg = s == b"C", s == b"G"
    nxt_g = np.r_[isg[1:], False]
    prv_c = np.r_[False, isc[:-1]]
    return int((isc & ~nxt_g).sum() + (isg & ~prv_c).sum())


def load_cov(path):
    """Bismark coverage: chrom, start(1-based), end, pct, meth, unmeth -> per chrom arrays."""
    d = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 4, 5], names=["chr", "pos", "m", "u"],
                    dtype={"chr": str, "pos": np.int64, "m": np.int32, "u": np.int32})
    d["pos0"] = d.pos - 1
    d["n"] = d.m + d.u
    out = {}
    for c, g in d.groupby("chr"):
        g = g.sort_values("pos0")
        out[c] = (g.pos0.to_numpy(), np.cumsum(np.r_[0, g.n.to_numpy()]))
    return out


def cov_sum(arr, chrom, s, e):
    if chrom not in arr:
        return 0
    pos, cs = arr[chrom]
    i, j = np.searchsorted(pos, s), np.searchsorted(pos, e)
    return int(cs[j] - cs[i])


def pilots(out, n_null, seed):
    fa = pysam.FastaFile(FASTA)
    fai = pd.read_csv(FASTA + ".fai", sep="\t", header=None, index_col=0)
    cand = C.random_loci(fai, n_null * 3, seed + 11)
    loci = [("Bap1", C.CHROM, C.SPAN[0])]
    for r in cand.itertuples():
        if "N" in fa.fetch(r.chrom, r.span_start, r.span_start + C.SPAN_LEN).upper():
            continue
        loci.append((f"{r.chrom}:{r.span_start}", r.chrom, r.span_start))
        if len(loci) == n_null + 1:
            break
    # eligible CH per window
    elig = {}
    for locus, chrom, s in loci:
        w = C.windows_for(chrom, s)
        elig[locus] = {k: sum(eligible_ch(fa.fetch(c, a, b)) for c, a, b in v) for k, v in w.items()}
    rows = []
    for m, f in WGBS_FILES.items():
        arr = load_cov(f)
        for locus, chrom, s in loci:
            w = C.windows_for(chrom, s)
            rows.append({"assay": "pilot_WGBS_CG", "library": m, "locus": locus,
                         "core": sum(cov_sum(arr, *x) for x in w["core"]),
                         "flank": sum(cov_sum(arr, *x) for x in w["flank"])})
        print(f"WGBS {m} done", flush=True)
        del arr
    for m in ["ctrl_3139", "ctrl_3200", "mut_3201", "mut_3391"]:
        bw = pyBigWig.open(str(EMP / f"{m}.nonCG.bw"))
        for locus, chrom, s in loci:
            w = C.windows_for(chrom, s)
            obs = {}
            for k, v in w.items():
                obs[k] = sum(len(bw.intervals(c, a, b) or []) for c, a, b in v)
            dc = -np.log(1 - obs["core"] / elig[locus]["core"])
            df = -np.log(1 - obs["flank"] / elig[locus]["flank"])
            rows.append({"assay": "pilot_EM_CH_sites", "library": m, "locus": locus,
                         "core": dc * elig[locus]["core"], "flank": df * elig[locus]["flank"],
                         "core_obs": obs["core"], "flank_obs": obs["flank"],
                         "core_elig": elig[locus]["core"], "flank_elig": elig[locus]["flank"]})
        bw.close()
        print(f"pilot EM {m} done", flush=True)
    cnt = pd.DataFrame(rows)
    cnt["condition"] = np.where(cnt.library.str.startswith("ctrl"), "control", "mutant")
    cnt["stage"] = "adult"
    cnt.to_csv(out / "pilot_counts.tsv.gz", sep="\t", index=False)
    return cnt


def summarise(cnt, assay):
    g = cnt.copy()
    ctrl = sorted(g.loc[g.condition == "control", "library"].unique())

    def ref(lib):
        r = [x for x in ctrl if x != lib]
        return r

    lr = C.retention_table(g, ref)
    null = lr[lr.locus != "Bap1"]
    phi, tau2, dn = C.calibrate(null)
    med = dn.groupby("library")["med"].first()
    q = dn.assign(c=dn.logret - dn.med).groupby("library")["c"].quantile([0.025, 0.975]).unstack()
    b = lr[lr.locus == "Bap1"].set_index("library")
    gb = g[g.locus == "Bap1"].set_index("library")
    mut, ctl = gb[gb.condition == "mutant"], gb[gb.condition == "control"]
    rho_mut = (mut.core.sum() / mut.flank.sum()) / (ctl.core.sum() / ctl.flank.sum())
    print(f"{assay}: phi={phi:.2f} tau={np.sqrt(tau2):.3f} n_null={null.locus.nunique()} "
          f"pooled labelled-mutant retention {rho_mut:.3f}", flush=True)
    res = []
    for lib in b.index:
        rho = float(np.exp(b.loc[lib, "logret"]))
        lo, hi, se = C.interval(rho, b.loc[lib, "V"], phi, tau2)
        keep, excl = C.scenario_check(rho, se, rho_mut)
        rref = ref(lib)
        res.append({"assay": assay, "stage": "adult", "library": lib, "label": gb.loc[lib, "condition"],
                    "core": gb.loc[lib, "core"], "flank": gb.loc[lib, "flank"],
                    "ref_core": gb.loc[rref, "core"].sum(), "ref_flank": gb.loc[rref, "flank"].sum(),
                    "retention": rho, "ret_lo": lo, "ret_hi": hi, "se_log": se,
                    "null_median_log": float(med[lib]), "null_q025": float(q.loc[lib, 0.025]),
                    "null_q975": float(q.loc[lib, 0.975]), "phi": phi, "tau": float(np.sqrt(tau2)),
                    "pooled_labelled_mut_retention": rho_mut,
                    "scenarios_not_excluded": keep, "scenarios_excluded": excl})
    return pd.DataFrame(res)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--n-null", type=int, default=1500)
    p.add_argument("--seed", type=int, default=20261219)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    em = deep_em(a.out)
    res = [summarise(em, "deep_EMseq_CH_features")]
    pc = pilots(a.out, a.n_null, a.seed)
    for assay, g in pc.groupby("assay"):
        res.append(summarise(g, assay))
    out = pd.concat(res, ignore_index=True)
    out.to_csv(a.out / "em_wgbs_retention.tsv", sep="\t", index=False, float_format="%.4g")
    pd.set_option("display.width", 250)
    print(out[["assay", "library", "label", "core", "flank", "retention", "ret_lo", "ret_hi",
               "null_median_log", "scenarios_not_excluded"]].to_string(index=False, float_format=lambda x: f"{x:.3f}"))


if __name__ == "__main__":
    main()
