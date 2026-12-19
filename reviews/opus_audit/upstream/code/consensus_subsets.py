# research/reviews/opus_audit/upstream/code/consensus_subsets.py
"""Follow-up to consensus_provenance.py for the two control consensus sets that the >=2-of-all-
control-libraries rule did not reproduce exactly (K119ub_ctrl.bed, ATAC_ctrl.bed).
Searches subsets of the candidate control libraries (and, for H2AK119ub, other control-like
H2AK119ub peak files in subtracted_bedfiles/) with the multiinter rule for k = 1..3 and reports
the best bp Jaccard and exact (+-1 bp) interval matches.
Output: results/consensus_subsets.tsv
"""
import itertools
import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from consensus_provenance import D, EPI, OUT, read, rule_multi_k, jaccard, n_exact  # noqa: E402


def candidates(pat, extra_pat=None):
    out = []
    for f in sorted(D.glob("*.bed")):
        n = f.name
        if n.startswith("._") or f.stat().st_size == 0:
            continue
        if re.search(pat, n) and re.search(r"ctr", n, re.I) and not re.search(r"P12|early|230815", n, re.I):
            out.append(n)
        elif extra_pat and re.search(extra_pat, n):
            out.append(n)
    return out


def main():
    rows = []
    for mark, cons_file, pat, extra in [("ATAC", "ATAC_ctrl.bed", r"ATAC", None),
                                         ("K119ub", "K119ub_ctrl.bed", r"H2AK119ub", r"H2AK119ub.*ctrl.*late|ctrl.*H2AK119ub.*late")]:
        cons = read(EPI / cons_file)
        names = candidates(pat, extra)
        libs = {n: read(D / n) for n in names}
        print(mark, len(names), names, flush=True)
        best = []
        for size in range(2, len(names) + 1):
            for sub in itertools.combinations(names, size):
                for k in (1, 2, 3):
                    if k > size:
                        continue
                    r = rule_multi_k([libs[n] for n in sub], k)
                    if not len(r):
                        continue
                    j = jaccard(r, cons)[0]
                    best.append((j, k, sub, len(r)))
        best.sort(reverse=True)
        for j, k, sub, n in best[:5]:
            ex = n_exact(rule_multi_k([libs[x] for x in sub], k), cons, 1)
            row = dict(mark=mark, k=k, n_libs=len(sub), libs=";".join(sub), n_intervals=n, n_consensus=len(cons),
                       bp_jaccard=round(j, 4), consensus_matched_pm1=ex)
            rows.append(row)
            print(row, flush=True)
    pd.DataFrame(rows).to_csv(OUT / "consensus_subsets.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
