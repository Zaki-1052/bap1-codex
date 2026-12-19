# research/reviews/opus_audit/genotype_sweep_dna_hic_rna/code/evoc_retention.py
"""Bap1 floxed-core retention in the 16 Biomodal evoC CG pools (8 adult, 8 P12).

Input: per-CpG Tabix exports `<sample>.genome.modc_quant.tsv.gz` (columns Chrom, Start
(1-based C of the CpG, strands merged), num_modC, num_mC, num_hmC, num_C, num_total, strand).
Adult: repos/quant_CG_adult (export of the late-output zarr, CG, --skip-rows-zero-counts);
P12: repos/bigwig/quant_CG. evoC was aligned to GRCm38 primary assembly; the Bap1 locus
(chr14:31.24-31.27 Mb) lies outside the chr14 FIX-patch spans (24.65-24.76 and
26.63-26.91 Mb; investigations/evoc_support/results/patch_placements.tsv).

Statistic: summed num_total over CpGs in core vs flank windows (common.py). Each read is
counted once per CpG it covers, so intervals come from the null calibration in common.py
using random autosomal loci with the identical geometry and a similar reference CpG count.
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as C  # noqa: E402

REPOS = Path("/data2/codex/repos")
SRC = {"adult": REPOS / "quant_CG_adult", "P12": REPOS / "bigwig" / "quant_CG"}
FASTA = "/data2/codex/work/reference_data/mm10.fa"
PATCH = Path("/data2/codex/research/investigations/evoc_support/results/patch_placements.tsv")
META = Path("/data2/codex/research/manifests/evoc_samples.tsv")


def libraries():
    m = pd.read_csv(META, sep="\t", usecols=["sample_id", "batch", "condition", "sex", "stage", "mice_pooled"])
    m["stage"] = m["stage"].map({"adult": "adult", "P12": "P12"})
    m["file"] = [SRC[s] / f"{i}.genome.modc_quant.tsv.gz" for i, s in zip(m.sample_id, m.stage)]
    assert all(f.exists() for f in m.file), "missing quant export"
    return m


def ref_cpgs(fa, chrom, s, e):
    return fa.fetch(chrom, s, e).upper().count("CG")


def has_n(fa, chrom, s, e):
    return "N" in fa.fetch(chrom, s, e).upper()


def count(tbx, wins):
    tot = 0
    rows = 0
    for chrom, s, e in wins:
        for line in tbx.fetch(chrom[3:], s, e):
            b = line.split("\t")
            pos0 = int(b[1]) - 1
            assert s <= pos0 < e
            tot += int(b[6])
            rows += 1
    return tot, rows


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--n-null", type=int, default=2000)
    p.add_argument("--seed", type=int, default=20261219)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    fa = pysam.FastaFile(FASTA)
    fai = pd.read_csv(FASTA + ".fai", sep="\t", header=None, index_col=0)
    libs = libraries()
    tbx = {r.sample_id: pysam.TabixFile(str(r.file)) for r in libs.itertuples()}

    # Bap1 windows
    bap = C.windows_for(C.CHROM, C.SPAN[0])
    bap_core_cpg = sum(ref_cpgs(fa, *w) for w in bap["core"])
    bap_flank_cpg = sum(ref_cpgs(fa, *w) for w in bap["flank"])
    print(f"Bap1 reference CpGs core {bap_core_cpg} flank {bap_flank_cpg}", flush=True)

    patches = pd.read_csv(PATCH, sep="\t")
    patches = patches[patches.category == "fix"]
    extra = [(r.chrom, r.start - 50000, r.end + 50000) for r in patches.itertuples()]
    cand = C.random_loci(fai, a.n_null * 4, a.seed, extra)
    loci = []
    for r in cand.itertuples():
        w = C.windows_for(r.chrom, r.span_start)
        if has_n(fa, r.chrom, w["flank"][0][1], w["flank"][1][2]):
            continue
        cc = sum(ref_cpgs(fa, *x) for x in w["core"])
        fc = sum(ref_cpgs(fa, *x) for x in w["flank"])
        if not (0.5 * bap_core_cpg <= cc <= 2 * bap_core_cpg and 0.5 * bap_flank_cpg <= fc <= 2 * bap_flank_cpg):
            continue
        loci.append((f"{r.chrom}:{r.span_start}", r.chrom, r.span_start, cc, fc))
        if len(loci) == a.n_null:
            break
    if len(loci) < a.n_null:
        raise RuntimeError(f"only {len(loci)} null loci passed filters")
    loci = [("Bap1", C.CHROM, C.SPAN[0], bap_core_cpg, bap_flank_cpg)] + loci
    pd.DataFrame(loci, columns=["locus", "chrom", "span_start", "core_ref_cpg", "flank_ref_cpg"]).to_csv(
        a.out / "evoc_loci.tsv", sep="\t", index=False)

    rows = []
    for k, (locus, chrom, s, cc, fc) in enumerate(loci):
        w = C.windows_for(chrom, s)
        for r in libs.itertuples():
            core, ncore = count(tbx[r.sample_id], w["core"])
            flank, nflank = count(tbx[r.sample_id], w["flank"])
            rows.append({"locus": locus, "library": r.sample_id, "stage": r.stage, "condition": r.condition,
                         "core": core, "flank": flank, "core_cpg_rows": ncore, "flank_cpg_rows": nflank})
        if k % 250 == 0:
            print(f"locus {k}/{len(loci)}", flush=True)
    cnt = pd.DataFrame(rows)
    cnt.to_csv(a.out / "evoc_counts.tsv.gz", sep="\t", index=False)

    res = []
    for stage, g in cnt.groupby("stage"):
        ctrl = sorted(g.loc[g.condition == "control", "library"].unique())

        def ref(lib):
            return [x for x in ctrl if x != lib]

        lr = C.retention_table(g, ref)
        null = lr[lr.locus != "Bap1"]
        phi, tau2, dn = C.calibrate(null)
        q = dn.assign(c=dn.logret - dn.med).groupby("library")["c"].quantile([0.025, 0.975]).unstack()
        med = dn.groupby("library")["med"].first()
        b = lr[lr.locus == "Bap1"].set_index("library")
        gb = g[g.locus == "Bap1"].set_index("library")
        mut = gb[gb.condition == "mutant"]
        ctl = gb[gb.condition == "control"]
        rho_mut = (mut.core.sum() / mut.flank.sum()) / (ctl.core.sum() / ctl.flank.sum())
        print(f"{stage}: phi={phi:.2f} tau={np.sqrt(tau2):.3f} n_null={null.locus.nunique()} "
              f"pooled labelled-mutant retention {rho_mut:.3f}", flush=True)
        for lib in b.index:
            rho = float(np.exp(b.loc[lib, "logret"]))
            lo, hi, se = C.interval(rho, b.loc[lib, "V"], phi, tau2)
            keep, excl = C.scenario_check(rho, se, rho_mut)
            rref = ref(lib)
            res.append({"assay": "evoC_CG", "stage": stage, "library": lib,
                        "label": gb.loc[lib, "condition"], "core": int(gb.loc[lib, "core"]),
                        "flank": int(gb.loc[lib, "flank"]),
                        "ref_core": int(gb.loc[rref, "core"].sum()), "ref_flank": int(gb.loc[rref, "flank"].sum()),
                        "core_cpg_rows": int(gb.loc[lib, "core_cpg_rows"]),
                        "retention": rho, "ret_lo": lo, "ret_hi": hi, "se_log": se,
                        "null_median_log": float(med[lib]), "null_q025": float(q.loc[lib, 0.025]),
                        "null_q975": float(q.loc[lib, 0.975]), "phi": phi, "tau": float(np.sqrt(tau2)),
                        "pooled_labelled_mut_retention": rho_mut,
                        "scenarios_not_excluded": keep, "scenarios_excluded": excl})
    out = pd.DataFrame(res)
    out.to_csv(a.out / "evoc_retention.tsv", sep="\t", index=False, float_format="%.4g")
    pd.set_option("display.width", 250)
    print(out[["stage", "library", "label", "core", "flank", "retention", "ret_lo", "ret_hi",
               "null_median_log", "scenarios_not_excluded"]].to_string(index=False, float_format=lambda x: f"{x:.3f}"))


if __name__ == "__main__":
    main()
