# research/reviews/opus_audit/meth_result5/code/common.py
"""Shared paths and helpers for the Methylation Result 5 audit (meth_result5).

All inputs are read-only. Outputs go to research/reviews/opus_audit/meth_result5/results.
"""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path("/data2/codex")
OUT = ROOT / "research/reviews/opus_audit/meth_result5"
RES = OUT / "results"
SCRATCH = ROOT / "work/scratch/opus_audit/meth_result5"
STATES = SCRATCH / "states"
HANDOFF = SCRATCH / "handoff"
DS = ROOT / "repos/mariner_hi-c/biomodal/downstream"
LAB_TABLES = DS / "plots/visualizations/tables"
COUNTS = ROOT / "research/investigations/counts/results"

STATE_ORDER = ["Active_Promoter", "Repressed_Promoter", "Bivalent_Promoter",
               "Polycomb", "Active_Enhancer", "Poised_Enhancer", "Unmarked"]
POLYCOMB_BROAD = {"Repressed_Promoter", "Polycomb", "Bivalent_Promoter"}
AUTOSOMES = [f"chr{i}" for i in range(1, 20)]
PAIRS = ["F", "M", "F-B2", "M-B2"]  # sex x batch matched control/mutant pools
SEED = 20261219


def chrom_bootstrap(df, stat, n=2000, seed=SEED, chrom_col="chr"):
    """Percentile interval for stat(df) resampling whole chromosomes.

    Genomic intervals only: conditions on the 8 pools and on the fitted calls.
    """
    rng = np.random.default_rng(seed)
    groups = {c: g for c, g in df.groupby(chrom_col)}
    keys = list(groups)
    vals = []
    for _ in range(n):
        pick = rng.choice(keys, size=len(keys), replace=True)
        boot = pd.concat([groups[k] for k in pick], ignore_index=True)
        v = stat(boot)
        if np.isfinite(v):
            vals.append(v)
    vals = np.asarray(vals)
    return float(np.quantile(vals, 0.025)), float(np.quantile(vals, 0.975)), len(vals)


def write(df, name):
    path = RES / name
    df.to_csv(path, sep="\t", index=False, float_format="%.6g")
    print(f"  wrote {path.relative_to(OUT)} ({len(df)} rows)")
