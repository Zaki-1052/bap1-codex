# share_matrix.py: pairwise sharing of exact E. coli fragment coordinates between libraries.
# For libraries A and B: fraction of A's distinct E. coli fragments (MAPQ >= 30, proper pairs) whose exact
# (start, end) also occurs in B, plus a 7-bp-shifted control. High sharing means the two reactions drew on
# the same limited pool of E. coli fragments (same reagent stock), not independent digestion.
# Also reports the mouse duplicate fraction in each every-4th-pair subsample.
# Usage: python -I share_matrix.py <scratch> <library_table(s) comma-separated> <out_dir>
import sys, itertools, numpy as np, pandas as pd, pysam
S, TABS, OUT = sys.argv[1:4]
libs = pd.concat([pd.read_csv(t, sep="\t") for t in TABS.split(",")], ignore_index=True).drop_duplicates("library")
def frags(path, contig):
    out = set(); n = 0
    with pysam.AlignmentFile(path, "rb", check_sq=False) as b:
        for r in b:
            if not r.is_read1 or r.mapping_quality < 30 or not r.is_proper_pair: continue
            if contig and r.reference_name != contig: continue
            s = min(r.reference_start, r.next_reference_start); n += 1
            out.add((s, s + abs(r.template_length)))
    return out, n
F = {}; rows = []
for lib in libs["library"]:
    F[lib], n = frags(f"{S}/bam/{lib}.nonmouse.bam", "ecoli_MG1655")
    rows.append(dict(library=lib, ecoli_pairs_mapq30=n, ecoli_distinct=len(F[lib])))
mat = pd.DataFrame(index=libs["library"], columns=libs["library"], dtype=float)
ctl = pd.DataFrame(index=libs["library"], columns=libs["library"], dtype=float)
for a, b in itertools.product(libs["library"], repeat=2):
    if a == b: continue
    mat.loc[a, b] = len(F[a] & F[b]) / max(len(F[a]), 1)
    ctl.loc[a, b] = len(F[a] & {(s + 7, e + 7) for s, e in F[b]}) / max(len(F[a]), 1)
mat.round(4).to_csv(f"{OUT}/ecoli_share_matrix.tsv", sep="\t")
ctl.round(5).to_csv(f"{OUT}/ecoli_share_matrix_shift7.tsv", sep="\t")
date = dict(zip(libs["library"], libs["collection_date"]))
long = [dict(a=a, b=b, same_date=date[a] == date[b], share=mat.loc[a, b], shift7=ctl.loc[a, b])
        for a, b in itertools.permutations(libs["library"], 2)]
long = pd.DataFrame(long)
# Lincoln-Petersen estimate of the number of distinct fragment species in a shared pool:
# N ~ |A| |B| / |A & B|. Unequal sampling probabilities across species bias this downward.
lp = []
for a, b in itertools.combinations(libs["library"], 2):
    k = len(F[a] & F[b])
    if k >= 100:
        lp.append(dict(a=a, b=b, na=len(F[a]), nb=len(F[b]), shared=k, N_hat=len(F[a]) * len(F[b]) / k))
lp = pd.DataFrame(lp); lp.to_csv(f"{OUT}/ecoli_pool_size_lincoln_petersen.tsv", sep="\t", index=False)
if len(lp): print("Lincoln-Petersen N_hat quantiles:", lp["N_hat"].quantile([0, .25, .5, .75, 1]).round(0).to_dict())
long.to_csv(f"{OUT}/ecoli_share_pairs.tsv", sep="\t", index=False)
pd.DataFrame(rows).to_csv(f"{OUT}/ecoli_distinct_fragments.tsv", sep="\t", index=False)
print(long.groupby("same_date")[["share", "shift7"]].describe().round(4).to_string())
pd.set_option("display.width", 300)
print(mat.round(2).to_string())
