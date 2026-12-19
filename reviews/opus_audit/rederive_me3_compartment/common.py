# research/reviews/opus_audit/rederive_me3_compartment/common.py
"""Shared helpers: decode sparse count keys written by count_fragments.py."""
import os
import numpy as np, pandas as pd

CNT = "/data2/codex/work/scratch/opus_audit/rederive_me3_compartment/counts"
LAB = "/data2/codex/work/scratch/opus_audit/rederive_me3_compartment/labels.npz"
HERE = os.path.dirname(os.path.abspath(__file__))
NCLS, NOVL, NDB, NAC, NPK = 8, 4, 9, 2, 4
CELLS = NCLS * NOVL * NDB * NAC * NPK
CLS = {1: "me3_only", 2: "bivalent", 3: "active", 4: "ub_other", 5: "flank", 6: "quiet_genic", 7: "quiet_inter"}
DBIN_LABEL = {0: "inside", 1: "0-5kb", 2: "5-10kb", 3: "10-20kb", 4: "20-50kb", 5: "50-100kb",
              6: "100-200kb", 7: "200-500kb", 8: ">500kb"}


def decode(df):
    k = df["key"].to_numpy()
    pc = k // CELLS
    c = k % CELLS
    acpk = c % NPK; c //= NPK
    ac = c % NAC; c //= NAC
    db = c % NDB; c //= NDB
    ovl = c % NOVL; cls = c // NOVL
    return pd.DataFrame({"pc": pc, "cls": cls, "ovl": ovl, "db": db, "ac": ac, "acpk": acpk,
                         "n": df["n"].to_numpy()})


def libraries():
    return pd.read_csv(f"{HERE}/libraries.tsv", sep="\t")


def load_counts(lib):
    return decode(pd.read_parquet(f"{CNT}/{lib}.parquet"))


def load_territory():
    return decode(pd.read_parquet(f"{CNT}/_territory.parquet"))


def pc1_values():
    z = np.load(LAB)
    return z["pc1_values"]  # index = pc - 1
