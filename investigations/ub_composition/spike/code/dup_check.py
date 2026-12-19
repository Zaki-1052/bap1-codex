# dup_check.py: are identical E. coli fragment coordinates shared between libraries (non-random ends) or
# library-specific (PCR duplicates)? Also mouse duplicate fraction in the every-4th-pair subsample, and
# E. coli 10 kb bins far below the pooled median. Usage: python -I dup_check.py <scratch> <out>
import sys, collections, numpy as np, pandas as pd, pysam
S, OUT = sys.argv[1:3]
libs = ["H2AK119ubLateCtrl2", "H2AK119ubLateMut2", "H3K27acLateCtrl1", "H3K27acLateMut1", "H3K27me3LateCtrl1", "H3K27me3LateMut1"]
def frags(path, contig=None, mapq=30):
    out = []
    with pysam.AlignmentFile(path, "rb", check_sq=False) as b:
        for r in b:
            if not r.is_read1 or r.mapping_quality < mapq or not r.is_proper_pair: continue
            if contig and r.reference_name != contig: continue
            s = min(r.reference_start, r.next_reference_start); e = s + abs(r.template_length)
            out.append((r.reference_name, s, e))
    return out
ec = {l: frags(f"{S}/bam/{l}.nonmouse.bam", "ecoli_MG1655") for l in libs}
sets = {l: set(v) for l, v in ec.items()}
rows = []
for l in libs:
    others = set().union(*[sets[o] for o in libs if o != l])
    n, u = len(ec[l]), len(sets[l])
    shared = len(sets[l] & others)
    # expected sharing if ends were random: approximate by shifting every fragment by +7 bp in the other libraries
    shifted = {(c, s + 7, e + 7) for o in libs if o != l for (c, s, e) in sets[o]}
    rows.append(dict(library=l, ecoli_pairs=n, ecoli_unique=u, ecoli_dup_fraction=1 - u / n,
                     unique_shared_with_other_libs=shared, frac_unique_shared=shared / u,
                     frac_shared_if_shifted_7bp=len(sets[l] & shifted) / u))
    m = frags(f"{S}/bam/{l}.mouse_sub.bam", None, 0)
    rows[-1].update(mouse_sub_pairs=len(m), mouse_sub_dup_fraction=1 - len(set(m)) / len(m))
d = pd.DataFrame(rows); d.to_csv(f"{OUT}/duplicate_sharing.tsv", sep="\t", index=False); print(d.round(4).to_string())
b = pd.read_csv(f"{OUT}/ecoli_bins_10kb_unique.tsv", sep="\t")
b = b[b["start"] < 4_640_000]
b["pooled"] = b[libs].sum(axis=1)
med = b["pooled"].median()
low = b[b["pooled"] < 0.3 * med][["start", "in_mask", "pooled"]]
low.assign(pooled_median=med).to_csv(f"{OUT}/ecoli_low_bins.tsv", sep="\t", index=False)
print("pooled median", med); print(low.to_string())
