# research/reviews/opus_audit/genotype_sweep_dna_hic_rna/code/common.py
"""Shared windows, random null loci and calibration helpers for the Bap1 recombination sweep.

Windows (0-based half-open, mm10 chr14), identical to primary Opus's settle_ctrl3 check:
  core  = exon 6 start .. exon 12 end of ENSMUST00000022458 = [31254032, 31256791)
  flank = [31243400, 31253400) and [31257400, 31267400)
The gaps 31253400-31254032 and 31256791-31257400 hold the loxP-bearing introns 5 and 12
and are excluded from both.

Retention of library i = (core_i/flank_i) / (sum core_ref / sum flank_ref), where the
reference is the pooled labelled controls of the same assay and stage, leaving out i.

Calibration: counts summed over cytosines (DNA methylation) or over contact partners
(Hi-C) are not independent reads, so binomial intervals are too narrow. The same statistic
is computed at random autosomal loci with the identical geometry (no deletion expected).
For each assay/stage, the squared log retention at null loci is regressed on its Poisson
term V = 1/c_i + 1/f_i + 1/C_ref + 1/F_ref:  E[log^2] = phi*V + tau^2  (phi = overdispersion,
tau^2 = locus-by-library variance not explained by counting). The Bap1 interval is
log(rho) +/- 1.96*sqrt(phi*V_bap1 + tau^2). Empirical null quantiles are reported as well.
"""
import numpy as np
import pandas as pd

CHROM = "chr14"
CORE = (31254032, 31256791)
FLANK_L = (31243400, 31253400)
FLANK_R = (31257400, 31267400)
SPAN = (FLANK_L[0], FLANK_R[1])
# offsets relative to the span start, for building null loci with identical geometry
OFFS = {"core": [(CORE[0] - SPAN[0], CORE[1] - SPAN[0])],
        "flank": [(FLANK_L[0] - SPAN[0], FLANK_L[1] - SPAN[0]),
                  (FLANK_R[0] - SPAN[0], FLANK_R[1] - SPAN[0])]}
SPAN_LEN = SPAN[1] - SPAN[0]
AUTOSOMES = [f"chr{i}" for i in range(1, 20)]
# regions excluded from null loci: Bap1 +/- 2 Mb, the lab's Math1-Cre artifact windows
# (tads/cre_artifact_blacklist.bed) widened to +/- 1 Mb, and FIX-patch spans on autosomes
EXCLUDE = [("chr14", 29254000, 33267000), ("chr6", 63725000, 65735000),
           ("chr8", 29000000, 51000000)]

# pool arithmetic scenarios for a library with three contributing mice; rho = pooled
# retention of correctly labelled mutants of that assay and stage
def scenarios(rho):
    return {"intact": 1.0,
            "ctrl_pool_one_het_cre": 1 - (1 - rho) / 6,       # one fl/+ Cre mouse of three
            "ctrl_pool_one_flfl_cre": (2 + rho) / 3,          # one deleted mouse of three
            "mut_pool_one_intact": (2 * rho + 1) / 3,         # one intact mouse of three
            "mut_pool_one_het_cre": (2 * rho + (1 + rho) / 2) / 3,  # one fl/+ Cre mouse of three
            "single_het_cre": 1 - (1 - rho) / 2,              # single animal fl/+ with Cre
            "recombined": rho}


def random_loci(fai, n, seed, extra_exclude=()):
    """Uniform random span starts on autosomes, avoiding the excluded regions."""
    rng = np.random.default_rng(seed)
    lens = {c: int(fai.loc[c, 1]) for c in AUTOSOMES}
    tot = np.array([lens[c] - SPAN_LEN - 2_000_000 for c in AUTOSOMES], dtype=float)
    p = tot / tot.sum()
    excl = list(EXCLUDE) + list(extra_exclude)
    out = []
    while len(out) < n:
        c = AUTOSOMES[rng.choice(len(AUTOSOMES), p=p)]
        s = int(rng.integers(1_000_000, lens[c] - SPAN_LEN - 1_000_000))
        e = s + SPAN_LEN
        if any(c == ec and s < ee and e > es for ec, es, ee in excl):
            continue
        out.append((c, s))
    return pd.DataFrame(out, columns=["chrom", "span_start"])


def windows_for(chrom, span_start):
    return {k: [(chrom, span_start + a, span_start + b) for a, b in v] for k, v in OFFS.items()}


def retention_table(counts, ref_mask_fn):
    """counts: DataFrame with columns library, locus, core, flank, plus group columns.
    ref_mask_fn(row_library) -> list of reference libraries. Returns log retention and V."""
    rows = []
    for locus, g in counts.groupby("locus"):
        g = g.set_index("library")
        for lib in g.index:
            ref = ref_mask_fn(lib)
            C, F = g.loc[ref, "core"].sum(), g.loc[ref, "flank"].sum()
            c, f = g.loc[lib, "core"], g.loc[lib, "flank"]
            if min(c, f, C, F) <= 0:
                continue
            rows.append({"locus": locus, "library": lib, "logret": np.log((c / f) / (C / F)),
                         "V": 1 / c + 1 / f + 1 / C + 1 / F})
    return pd.DataFrame(rows)


def calibrate(null):
    """Fit E[log^2] = phi*V + tau^2 by least squares on null loci (logret centred per library
    on its null median). Returns phi, tau2 and empirical quantiles of centred logret."""
    d = null.copy()
    d["med"] = d.groupby("library")["logret"].transform("median")
    d["z2"] = (d["logret"] - d["med"]) ** 2
    X = np.column_stack([d["V"].to_numpy(), np.ones(len(d))])
    beta, *_ = np.linalg.lstsq(X, d["z2"].to_numpy(), rcond=None)
    phi, tau2 = float(beta[0]), float(max(beta[1], 0.0))
    if phi <= 0:
        raise RuntimeError(f"non-positive overdispersion fit phi={phi}")
    return phi, tau2, d


def interval(rho, V, phi, tau2):
    se = np.sqrt(phi * V + tau2)
    return rho * np.exp(-1.96 * se), rho * np.exp(1.96 * se), se


def scenario_check(rho, se, rho_mut):
    """For each scenario value s, |log(rho/s)| <= 1.96*se means not excluded."""
    sc = scenarios(rho_mut)
    keep = [k for k, s in sc.items() if abs(np.log(rho / s)) <= 1.96 * se]
    excl = [k for k, s in sc.items() if abs(np.log(rho / s)) > 1.96 * se]
    return ";".join(keep), ";".join(excl)
