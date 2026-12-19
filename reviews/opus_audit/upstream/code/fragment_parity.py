# research/reviews/opus_audit/upstream/code/fragment_parity.py
"""Audit check (upstream unit, items 1-2): parity of Opus's lab-BAM fragment parquets
(research/code/opus/bam_fragments.py -> work/retained/opus/fragments/) with full-pair fragment
files made from the SAME BAMs by Astra's pairs.cpp route (outer endpoints, pair-minimum MAPQ).

bam_fragments.py keeps read-1 records of proper pairs with TLEN > 0 only, i.e. pairs whose read 1
is the leftmost mate. This check measures (a) the fraction of pairs retained, (b) whether the
retained set equals the full-pair rows with fwd_r1 == 1, (c) MAPQ disagreement (read-1 MAPQ vs pair
minimum), and (d) the consequence for class shares and unit-paired log2 mutant/control effects,
using the O1 class labels and the O1 fragment rule (MAPQ>=30, drop duplicate (ch,left,span),
midpoint bin).

Reference full-pair files (pairs.cpp route, same lab BAMs):
  H3K27acEarly*   work/retained/fragments/original/            (Astra, fragments/README.md)
  H2AK119ubEarly* work/scratch/opus/other_assays/fragments/    (Opus delegate, other_assays/code/bam_pairs.py)
  H3K27me3Early*  work/retained/polycomb/bam_fragments/        (Astra polycomb, polycomb/code/bam_sources.py)
  RING1B          work/retained/polycomb/bam_fragments/Ring1B{ctrl,mut}N (sample sheet Ring1B_instance.csv)
Outputs: results/fragment_parity_libraries.tsv, results/fragment_parity_effects.tsv
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

BIN = 50
CHROMS = [f"chr{i}" for i in range(1, 20)]
CLASSES = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only", "unreadable"]
READABLE = CLASSES[:-1]
LABELS = "/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"
META = "/data2/codex/research/investigations/fragments/results/public_metadata.tsv"
OWN = Path("/data2/codex/work/retained/opus/fragments")
OUT = Path(__file__).resolve().parents[1] / "results"

RING = {  # Opus file stem -> polycomb sample (Ring1B_instance.csv order: ctrl1..3 = 260810 idx 1,3,5; ctrl4 = 260430 idx 9)
    "RING1B_260810_1_ctrl": "Ring1Bctrl1", "RING1B_260810_3_ctrl": "Ring1Bctrl2", "RING1B_260810_5_ctrl": "Ring1Bctrl3",
    "RING1B_260430_9_ctrl": "Ring1Bctrl4", "RING1B_260810_2_mut": "Ring1Bmut1", "RING1B_260810_4_mut": "Ring1Bmut2",
    "RING1B_260810_6_mut": "Ring1Bmut3", "RING1B_260430_10_mut": "Ring1Bmut4",
}


def libraries():
    m = pd.read_csv(META, sep="\t", dtype=str).set_index("public_name")
    rows = []
    for pre, mark, ref in [("H3K27acEarly", "ac_P12", Path("/data2/codex/work/retained/fragments/original")),
                           ("H2AK119ubEarly", "ub_P12", Path("/data2/codex/work/scratch/opus/other_assays/fragments")),
                           ("H3K27me3Early", "me3_P12", Path("/data2/codex/work/retained/polycomb/bam_fragments"))]:
        for g in ["Ctrl", "Mut"]:
            for i in range(1, 5):
                n = f"{pre}{g}{i}"
                rows.append((n, mark, OWN / f"{n}.parquet", ref / f"{n}.parquet", m.loc[n, "collection_date"],
                             f"{m.loc[n, 'collection_date']}_p{i}", g.lower()))
    for stem, ps in RING.items():
        _, run, idx, g = stem.split("_")
        rows.append((stem, "ring1b", OWN / f"{stem}.parquet", Path("/data2/codex/work/retained/polycomb/bam_fragments") / f"{ps}.parquet",
                     run, f"{run}_pair{(int(idx) + 1) // 2}", g))
    df = pd.DataFrame(rows, columns=["name", "mark", "opus", "full", "date", "pair", "genotype"])
    for p in list(df.opus) + list(df.full):
        if not Path(p).exists():
            raise FileNotFoundError(p)
    return df


def key(t):
    return (t.ch.to_numpy(np.uint64) << np.uint64(48)) | (t.left.to_numpy(np.uint64) << np.uint64(16)) | t.span.to_numpy(np.uint64)


def classes(t, lab):
    cls = np.zeros(len(CLASSES), np.int64)
    for ch, sub in t.groupby("ch"):
        c = f"chr{int(ch)}"
        mid = (sub.left.to_numpy(np.int64) + sub.span.to_numpy(np.int64) // 2) // BIN
        mid = np.minimum(mid, lab[c].size - 1)
        cls += np.bincount(lab[c][mid], minlength=len(CLASSES))
    return cls


def rule(t):
    return t[t.mapq >= 30].drop_duplicates(["ch", "left", "span"])


def main():
    z = np.load(LABELS)
    lab = {c: z[f"lab_{c}"] for c in CHROMS}
    libs = libraries()
    recs = []
    for r in libs.itertuples():
        o = pq.read_table(r.opus, columns=["ch", "left", "span", "mapq"]).to_pandas()
        f = pq.read_table(r.full, columns=["ch", "left", "span", "mapq", "fwd_r1"]).to_pandas()
        rec = {"name": r.name, "mark": r.mark, "date": r.date, "pair": r.pair, "genotype": r.genotype,
               "opus_path": str(r.opus), "full_path": str(r.full), "n_opus": len(o), "n_full": len(f),
               "frac_retained": len(o) / len(f), "n_full_fwd_r1": int((f.fwd_r1 == 1).sum())}
        # (b) is the Opus set the fwd_r1==1 subset? compare multisets of (ch,left,span)
        ko = np.sort(key(o))
        kf1 = np.sort(key(f[f.fwd_r1 == 1]))
        rec["opus_equals_full_fwd_r1_multiset"] = bool(len(ko) == len(kf1) and np.array_equal(ko, kf1))
        kfa = np.unique(key(f))
        rec["frac_opus_keys_in_full"] = float(np.isin(ko, kfa, assume_unique=False).mean())
        # (c) MAPQ: Opus uses read-1 MAPQ; full uses min(read1, read2). Compare on the fwd_r1 subset via sorted keys+mapq
        a = o.assign(k=key(o)).sort_values(["k", "mapq"]).reset_index(drop=True)
        b = f[f.fwd_r1 == 1]
        b = b.assign(k=key(b)).sort_values(["k", "mapq"]).reset_index(drop=True)
        if len(a) == len(b) and np.array_equal(a.k.to_numpy(), b.k.to_numpy()):
            qa, qb = a.mapq.to_numpy(), b.mapq.to_numpy()
            rec["frac_mapq_read1_ge30_pairmin_lt30"] = float(((qa >= 30) & (qb < 30)).mean())
            rec["frac_mapq_read1_lt30_pairmin_ge30"] = float(((qa < 30) & (qb >= 30)).mean())
        # (d) class counts under the O1 rule
        for tag, t in [("opus", o), ("full", f[["ch", "left", "span", "mapq"]]), ("full_fwd1", f[f.fwd_r1 == 1][["ch", "left", "span", "mapq"]])]:
            u = rule(t)
            rec[f"{tag}_n_rule"] = len(u)
            cls = classes(u, lab)
            for i, c in enumerate(CLASSES):
                rec[f"{tag}_{c}"] = int(cls[i])
        recs.append(rec)
        print({k: rec[k] for k in ["name", "n_opus", "n_full", "frac_retained", "opus_equals_full_fwd_r1_multiset",
                                    "frac_opus_keys_in_full", "opus_n_rule", "full_n_rule"]}, file=sys.stderr, flush=True)
    df = pd.DataFrame(recs)
    df.to_csv(OUT / "fragment_parity_libraries.tsv", sep="\t", index=False)
    rows = []
    for tag in ["opus", "full", "full_fwd1"]:
        tot = df[[f"{tag}_{c}" for c in READABLE]].sum(axis=1)
        s = pd.DataFrame({"mark": df.mark, "pair": df.pair, "date": df.date, "genotype": df.genotype})
        for c in READABLE:
            s[c] = df[f"{tag}_{c}"] / tot
        s["quiet"] = s.quiet_inter + s.quiet_genic
        for (mark, unit), sub in s.groupby(["mark", "pair"]):
            if set(sub.genotype) != {"ctrl", "mut"}:
                continue
            row = {"version": tag, "mark": mark, "unit": unit}
            for c in READABLE + ["quiet"]:
                row[c] = np.log2(sub.loc[sub.genotype == "mut", c]).mean() - np.log2(sub.loc[sub.genotype == "ctrl", c]).mean()
            row["me3_only_minus_quiet"] = row["me3_only"] - row["quiet"]
            rows.append(row)
    e = pd.DataFrame(rows)
    m = e.groupby(["version", "mark"]).mean(numeric_only=True).reset_index().assign(unit="mean")
    e = pd.concat([e, m])
    e.to_csv(OUT / "fragment_parity_effects.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(m.round(4).to_string(index=False))
    w = m.pivot(index="mark", columns="version")
    print("\nmax |opus - full| over classes, by mark:")
    for mark in m.mark.unique():
        a = m[(m.mark == mark) & (m.version == "opus")][READABLE + ["quiet", "me3_only_minus_quiet"]].to_numpy()
        b = m[(m.mark == mark) & (m.version == "full")][READABLE + ["quiet", "me3_only_minus_quiet"]].to_numpy()
        print(mark, np.round(np.abs(a - b).max(), 4))


if __name__ == "__main__":
    main()
