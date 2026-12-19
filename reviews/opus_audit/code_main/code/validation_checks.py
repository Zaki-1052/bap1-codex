# research/reviews/opus_audit/code_main/code/validation_checks.py
"""Consolidated, logged versions of the checks first run inline during this audit, plus a wider
validation of the corrected extractor.

A. Opus (defective) vs Astra all-pair files, 8 P12 H3K27ac libraries: Opus keys contained in Astra's
   all-pair set; overlap with Astra's fwd_r1 subset (TLEN>0 means 'read 1 leftmost', which differs from
   'read 1 forward' for a small fraction of pairs, so the fwd_r1 multiset is not expected to be identical).
B. Corrected (fixed) files vs an independent all-pair route for all 32 libraries:
   H3K27acEarly* -> Astra work/retained/fragments/original/ (pairs.cpp on the same BAMs);
   H2AK119ubEarly* -> other_assays scratch fragments (collate + pairs);
   RING1B_* and H3K27me3Early* -> work/retained/polycomb/bam_fragments/ (pairs route, used by other_assays).
   Compares row counts and (ch, left, span) multisets.
C. Label array rebuilt from inputs vs retained labels_50bp.npz.
D. Canonical-group ranges and P12 fractions from temporal_audit outputs (original and corrected).
E. Matched contrasts: original rerun vs original file; corrected vs clean-only.
"""
from datetime import datetime, timezone

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

R = "/data2/codex/research/reviews/opus_audit/code_main/"
FIX = "/data2/codex/work/scratch/opus_audit/code_main/fragments_fixed/"
OPUS = "/data2/codex/work/retained/opus/fragments/"
ASTRA = "/data2/codex/work/retained/fragments/original/"
OA = "/data2/codex/work/scratch/opus/other_assays/fragments/"
PC = "/data2/codex/work/retained/polycomb/bam_fragments/"
RING = {"RING1B_260810_1_ctrl": "Ring1Bctrl1", "RING1B_260810_3_ctrl": "Ring1Bctrl2", "RING1B_260810_5_ctrl": "Ring1Bctrl3",
        "RING1B_260430_9_ctrl": "Ring1Bctrl4", "RING1B_260810_2_mut": "Ring1Bmut1", "RING1B_260810_4_mut": "Ring1Bmut2",
        "RING1B_260810_6_mut": "Ring1Bmut3", "RING1B_260430_10_mut": "Ring1Bmut4"}  # lab index -> other_assays sample (counts_RING1B_adult_pairs.tsv lab_index)


def now():
    return datetime.now(timezone.utc).isoformat()


def key(df):
    return np.sort((df.ch.to_numpy(np.uint64) << np.uint64(48)) | (df.left.to_numpy(np.uint64) << np.uint64(16)) | df.span.to_numpy(np.uint64))


def load(path):
    return pq.read_table(path, columns=["ch", "left", "span", "mapq"]).to_pandas()


print(now(), "A. Opus defective files vs Astra all-pair files")
rows = []
for g in ["Ctrl", "Mut"]:
    for i in range(1, 5):
        n = f"H3K27acEarly{g}{i}"
        a = pq.read_table(ASTRA + n + ".parquet", columns=["ch", "left", "span", "fwd_r1"]).to_pandas()
        o = load(OPUS + n + ".parquet")
        ka, k1, ko = key(a), key(a[a.fwd_r1 == 1]), key(o)
        rows.append({"library": n, "opus_rows": len(o), "astra_rows": len(a), "opus_frac_of_astra": len(o) / len(a),
                     "opus_keys_in_astra": float(np.isin(ko, ka).mean()), "opus_keys_in_astra_fwd_r1": float(np.isin(ko, k1).mean())})
        print(now(), rows[-1], flush=True)
pd.DataFrame(rows).to_csv(R + "results/validation_opus_vs_astra.tsv", sep="\t", index=False)

print(now(), "B. corrected files vs independent all-pair routes")
rows = []
for f in sorted(pd.read_csv(R + "code/fixed_jobs.txt", sep=" ", header=None)[1]):
    stem = f.replace(".parquet", "")
    if stem.startswith("H3K27acEarly"):
        ref, route = ASTRA + f, "astra_original_pairs"
    elif stem.startswith("H2AK119ubEarly"):
        ref, route = OA + f, "other_assays_pairs"
    elif stem.startswith("H3K27me3Early"):
        ref, route = PC + f, "polycomb_pairs"
    else:
        ref, route = PC + RING[stem] + ".parquet", "polycomb_pairs"
    x, y = load(FIX + f), load(ref)
    kx, ky = key(x), key(y)
    same = bool(kx.size == ky.size and np.array_equal(kx, ky))
    rows.append({"library": stem, "reference": ref, "route": route, "fixed_rows": len(x), "ref_rows": len(y), "multiset_equal": same,
                 "fixed_q30": int((x.mapq >= 30).sum()), "ref_q30_pairmin": int((y.mapq >= 30).sum()),
                 "fixed_keys_in_ref": float(np.isin(kx, ky).mean()) if not same else 1.0})
    print(now(), rows[-1], flush=True)
B = pd.DataFrame(rows)
B.to_csv(R + "results/validation_fixed_vs_reference.tsv", sep="\t", index=False)
print("B summary: multiset equal in", int(B.multiset_equal.sum()), "of", len(B))

print(now(), "C. label array rebuild")
a = np.load("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz")
b = np.load("/data2/codex/work/scratch/opus_audit/code_main/labels_rebuild.npz")
print("same keys", sorted(a.files) == sorted(b.files), len(a.files), "| arrays differing:", [k for k in a.files if not np.array_equal(a[k], b[k])])

print(now(), "D. canonical ranges")
for f in ["temporal_audit_original_counts_groups.tsv", "temporal_audit_fixedfrag_groups.tsv"]:
    c = pd.read_csv(R + "results/" + f, sep="\t")
    c = c[c.group == "canonical_ubUp_acDown"]
    print(f)
    print(c[["adult_ub_heldout", "adult_ac_heldout", "p12_ub", "p12_ac", "ctrl_dev_ac", "ctrl_dev_ac_heldout_ctrls"]].agg(["mean", "min", "max"]).round(3).to_string())
    print("fraction ub", round(c.p12_ub.mean() / c.adult_ub_heldout.mean(), 3), "ac", round(c.p12_ac.mean() / c.adult_ac_heldout.mean(), 3),
          "| ratio-of-sums fractions ub", round(c.p12_ub_ros.mean() / c.adult_ub_heldout_ros.mean(), 3), "ac", round(c.p12_ac_ros.mean() / c.adult_ac_heldout_ros.mean(), 3))

print(now(), "E. matched contrasts")
o = pd.read_csv("/data2/codex/research/investigations/ub_composition/compartment/matched_contrasts.tsv", sep="\t")
r = pd.read_csv(R + "results/matched_contrasts_original_rerun.tsv", sep="\t")
m = o.merge(r, on=["focal", "pc", "mark", "age"])
print("original rerun vs original:", len(o), len(r), len(m), "max abs diff", float((m.mean_x - m.mean_y).abs().max()))
a = pd.read_csv(R + "results/matched_contrasts_fixedfrag.tsv", sep="\t")
b = pd.read_csv(R + "results/matched_contrasts_cleanonly.tsv", sep="\t")
m = a.merge(b, on=["focal", "pc", "mark", "age"], suffixes=("_all", "_clean"))
m["delta"] = m.mean_clean - m.mean_all
m.to_csv(R + "results/matched_contrasts_clean_compare.tsv", sep="\t", index=False)
print("clean-only vs all PC1 bins (corrected fragments): cells", len(m), "max |delta|", round(float(m.delta.abs().max()), 4),
      "| n_neg changes:", int((m.n_neg_all != m.n_neg_clean).sum()))
print(now(), "done")
