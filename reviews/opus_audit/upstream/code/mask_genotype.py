# research/reviews/opus_audit/upstream/code/mask_genotype.py
"""Audit check (upstream unit, item 6): does the laboratory hard-masked mm10 (about 45% of autosomal
50 bp bins labelled 'unreadable' in the O1 labels) remove a genotype-dependent part of the H2AK119ub
signal? Uses Astra's full-mm10 realignments of three adult H2AK119ub date pairs
(work/retained/masking/fragments; same trimmed reads as the lab-index files) and asks, per library,
what share of unique MAPQ>=30 autosomal fragments falls in lab-unreadable bins (O1 label 7).
A genotype difference in that share is a shift of the readable denominator: it multiplies every O1
class share in that library by the same factor (cancels in class-minus-class contrasts, not in
single-class log ratios). Also reports the lab-index files' proper-pair fractions by date (receipts).
Output: results/mask_genotype.tsv
"""
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

BIN = 50
CHROMS = [f"chr{i}" for i in range(1, 20)]
LABELS = "/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"
FULL = Path("/data2/codex/work/retained/masking/fragments")
LABIDX = Path("/data2/codex/work/retained/fragments")
META = "/data2/codex/research/investigations/fragments/results/public_metadata.tsv"
OUT = Path(__file__).resolve().parents[1] / "results"


def share_unreadable(path, lab):
    t = pq.read_table(path, columns=["ch", "left", "span", "mapq"]).to_pandas()
    t = t[t.mapq >= 30].drop_duplicates(["ch", "left", "span"])
    un = 0
    for ch, sub in t.groupby("ch"):
        c = f"chr{int(ch)}"
        mid = np.minimum((sub.left.to_numpy(np.int64) + sub.span.to_numpy(np.int64) // 2) // BIN, lab[c].size - 1)
        un += int((lab[c][mid] == 7).sum())
    return len(t), un


def main():
    z = np.load(LABELS)
    lab = {c: z[f"lab_{c}"] for c in CHROMS}
    meta = pd.read_csv(META, sep="\t", dtype=str)
    meta = meta[meta.public_name.str.startswith("H2AK119ubLate")]
    rows = []
    for _, r in meta.iterrows():
        for ref, d in [("full_mm10", FULL), ("lab_index", LABIDX)]:
            p = d / f"{r.run_accession}.parquet"
            if not p.exists():
                continue
            n, un = share_unreadable(p, lab)
            rows.append({"public_name": r.public_name, "date": r.collection_date,
                         "genotype": "mut" if "Mut" in r.public_name else "ctrl", "reference": ref,
                         "n_unique_q30": n, "n_in_lab_unreadable": un, "frac_in_lab_unreadable": un / n})
            print(rows[-1], flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "mask_genotype.tsv", sep="\t", index=False)
    f = df[df.reference == "full_mm10"]
    eff = []
    for d, g in f.groupby("date"):
        if set(g.genotype) != {"ctrl", "mut"}:
            continue
        rm = g[g.genotype == "mut"]
        rc = g[g.genotype == "ctrl"]
        eff.append({"date": d, "frac_unreadable_ctrl": rc.frac_in_lab_unreadable.mean(),
                    "frac_unreadable_mut": rm.frac_in_lab_unreadable.mean(),
                    "log2_mut_ctrl_readable_share": np.log2(1 - rm.frac_in_lab_unreadable.mean()) - np.log2(1 - rc.frac_in_lab_unreadable.mean()),
                    "log2_mut_ctrl_unreadable_share": np.log2(rm.frac_in_lab_unreadable.mean()) - np.log2(rc.frac_in_lab_unreadable.mean())})
    e = pd.DataFrame(eff)
    e.to_csv(OUT / "mask_genotype_pairs.tsv", sep="\t", index=False)
    print(e.round(4).to_string(index=False))
    print("mean log2 mut/ctrl readable share:", round(e.log2_mut_ctrl_readable_share.mean(), 4))


if __name__ == "__main__":
    main()
