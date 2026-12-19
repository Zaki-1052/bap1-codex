# research/reviews/opus_audit/snp_blocks/verify/code/ub_core_peaks.py
"""Does carrying the chr8 Cre-linked haplotype, rather than Bap1 genotype, make a library gain H2AK119ub at the DiffBind
'up' peaks of chr8? Per adult ub library (full-depth fragment files, unique MAPQ>=30 fragments by midpoint), fragments per
million in: up peaks in chr8:49-69 (core), up peaks in chr8:32-44 (flank), up peaks genome-wide outside chr8:30-72
(reference for 'how mutant-like is this library'), invariant peaks outside chr8:30-72 (denominator check).
Carrier status per library is taken from the verifier's own window calls (results/k6/window_calls.tsv.gz).
Usage: python ub_core_peaks.py <out_tsv>
"""
import sys, time
import numpy as np, pandas as pd, pyarrow.parquet as pq
print("#", time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
L = pd.read_csv("/data2/codex/research/reviews/opus_audit/snp_blocks/results/libraries.tsv", sep="\t")
L = L[L.assay == "H2AK119ub"]
P = {}
for k in ["up", "invariant"]:
    b = pd.read_csv(f"/data2/codex/repos/early-modality/data/PI/adult/K119ub_fullpeak_{k}.bed", sep="\t", header=None, usecols=[0, 1, 2])
    b.columns = ["chrom", "s", "e"]; P[k] = b[b.chrom.str.match(r"^chr\d+$")]
def sets():
    up, inv = P["up"], P["invariant"]
    in8 = lambda d, lo, hi: (d.chrom == "chr8") & ((d.s + d.e) / 2 >= lo * 1e6) & ((d.s + d.e) / 2 < hi * 1e6)
    return {"up_core49_69": up[in8(up, 49, 69)], "up_flank32_44": up[in8(up, 32, 44)],
            "up_ref_outside": up[~in8(up, 30, 72)], "inv_ref_outside": inv[~in8(inv, 30, 72)]}
S = sets()
print({k: len(v) for k, v in S.items()})
def count(t, peaks):
    n = 0
    for c, g in peaks.groupby("chrom"):
        ch = int(c[3:])
        sub = t[t.ch == ch]
        mid = np.sort(sub.left.to_numpy(np.int64) + sub.span.to_numpy(np.int64) // 2)
        n += int((np.searchsorted(mid, g.e.to_numpy(), "left") - np.searchsorted(mid, g.s.to_numpy(), "left")).sum())
    return n
Wc = pd.read_csv("/data2/codex/research/reviews/opus_audit/snp_blocks/verify/results/k6/window_calls.tsv.gz", sep="\t")
rows = []
for r in L.itertuples():
    t = pq.read_table(f"/data2/codex/work/retained/fragments/{r.run_accession}.parquet", columns=["ch", "left", "span", "mapq"]).to_pandas()
    t = t[(t.mapq >= 30) & (t.ch <= 19)].drop_duplicates(["ch", "left", "span"])
    tot = len(t)
    rec = dict(lib=r.lib, genotype=r.genotype, srr=r.run_accession, unique_q30_autosomal=tot)
    for k, v in S.items():
        rec[k + "_fpm"] = count(t, v) / tot * 1e6
    w = Wc[(Wc.lib == r.lib) & (Wc.chrom == "chr8")]
    rec["core_calls_56_68"] = ",".join(f"{m}:{c[0]}" for m, c in zip(w.mb, w.call) if 56 <= m <= 68)
    rec["flank_calls_33_41"] = ",".join(f"{m}:{c[0]}" for m, c in zip(w.mb, w.call) if 33 <= m <= 41)
    rows.append(rec)
R = pd.DataFrame(rows)
for k in ["up_core49_69", "up_flank32_44", "up_ref_outside"]:
    R[k + "_over_inv"] = R[k + "_fpm"] / R["inv_ref_outside_fpm"]
R.to_csv(sys.argv[1], sep="\t", index=False, float_format="%.5g")
pd.set_option("display.width", 250)
print(R.drop(columns=["srr"]).round(3).to_string())
