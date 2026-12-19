# research/reviews/opus_audit/genotype_sweep_dna_hic_rna/verify/code/junction_test.py
"""Verifier: redo the auditor's exon 5->13 junction test for adult controls with STAR's own
unique junction counts (SJ.out.tab, one count per read pair) instead of k-mer reads (both mates,
duplicates kept). Same model as the auditor: mutant odds O_m = (sum 5|13)/(sum 5|6) over the 7
mutants; with DNA recombined fraction r = 0.78 (auditor's adult value), detection factor
k = O_m (1 - r)/r; a fl/+;Cre animal has recombined fraction r/2, odds O_h = (r/2) k / (1 - r/2).
P(0 | fl/+;Cre) = exp(-O_h * n_5|6). Also P(0 | fl/fl;Cre) = exp(-O_m * n_5|6)."""
import math
import sys
import pandas as pd
d = pd.read_csv(sys.argv[1], sep="\t", comment="#")
m = d[d.library.str.contains("Mut")]
O_m = m.sj5_13_unique.sum() / m.sj5_6_unique.sum()
r = 0.78
k = O_m * (1 - r) / r
O_h = (r / 2) * k / (1 - r / 2)
print(f"mutant odds (STAR fragments) {m.sj5_13_unique.sum()}/{m.sj5_6_unique.sum()} = {O_m:.3f}; het odds {O_h:.3f}")
for row in d[d.library.str.contains("Ctrl")].itertuples():
    print(f"{row.library}\t5|6={row.sj5_6_unique}\t5|13={row.sj5_13_unique}\tP(0|fl/+;Cre)={math.exp(-O_h*row.sj5_6_unique):.3f}\tP(0|fl/fl;Cre)={math.exp(-O_m*row.sj5_6_unique):.2e}")
