# research/reviews/opus_audit/docfix/verify/code/check_concordance.py
"""Claim-by-claim concordance between investigations/ub_composition/README.md and OPUS_REPORT.md
(the version committed in 0de7162, 21:47 UTC). Each row names one quantity, the README wording and
the report wording; both substrings must be present (dashes and minus signs normalized). Quantities
that the README states but the report does not are listed with the source file checked by hand.
Usage: python -I check_concordance.py README REPORT OUT.tsv"""
import sys, re, csv
def norm(s):
    for a, b in [('\u2212', '-'), ('\u2013', '-'), ('\u2014', '-'), ('\u00a0', ' '), ('\u2192', '->')]:
        s = s.replace(a, b)
    return re.sub(r'\s+', ' ', s)
U, R = (norm(open(p, encoding='utf-8').read()) for p in sys.argv[1:3])
pairs = [
 ("H2AK119ub lab-scale offset", "log2 -0.276; dates -0.17 to -0.44", "-0.276 (-0.299, -0.435, -0.172, -0.200)"),
 ("H3K27ac date-paired offset", "+0.152 (-0.046, +0.341, +0.161)", "+0.152 (-0.046, +0.341, +0.161)"),
 ("H3K27me3 date-paired offset", "+0.236 (+0.159, +0.379, +0.172)", "+0.236 (+0.159, +0.379, +0.172)"),
 ("Tracks made by the percentile rule", "220 of 238", "220 of 238"),
 ("Gene bodies depth / lab", "-0.23 (70% of genes negative) and the aggregate over all gene territory -0.04; on the lab scale -0.48 (87%) and -0.31", "median -0.23 (70% of genes negative) on the depth scale and -0.48 (87%) on the lab scale. Over all gene territory -0.04 versus -0.31"),
 ("Active-site gain; without Ctrl3", "+0.33 log2, positive on all four collection dates (+0.31 without", "+0.33, positive on all four adult collection dates. Without the Cre-positive control the gain is +0.31"),
 ("Decile trend ub", "from +0.08 in the lowest decile to +0.46", "from +0.08 to +0.46 across deciles"),
 ("Like-for-like hold-out", "+0.07 -> +0.44", "+0.07 -> +0.44"),
 ("Decile trend ac", "from -0.12 in the lowest decile to -0.42 in decile 9 (-0.38 in the top decile)", "from -0.12 in the lowest decile to -0.42 in decile 9 (-0.38 in the top decile)"),
 ("Nucleosomal, 1-2 kb", "peaks 1-2 kb from accessible summits", "peaks 1-2 kb from accessible summits"),
 ("P12 fractions", "about 3,650 elements selected for the adult pattern, about half of the held-out adult H2AK119ub gain (45%) and a third of the H3K27ac loss (33.5%)", "about 3,650 elements selected for the adult pattern, P12 already shows 45% of the held-out adult H2AK119ub gain and 33.5% of the H3K27ac loss"),
 ("Two ages caveat", "Two ages from different animals cannot order events within cells", "Two ages from different animals cannot order events within cells"),
 ("Comparator: all unmarked", "-0.001 (-0.028 without the Cre-positive control)", "-0.001 (-0.028 without Ctrl3)"),
 ("Comparator: matched A/B", "-0.15 in A, +0.21 in B (+0.11 to +0.21 across quintile conventions)", "+0.21 (+0.11 to +0.21 across quintile conventions)"),
 ("Comparator: equal density", "-0.28 to -0.41", "-0.28 to -0.41"),
 ("Comparator: local surround", "+0.08 to +0.16", "+0.08 to +0.16"),
 ("H3K27me3 active, raw", "+1.14 vs +0.48, larger in all four pairs", "+1.14 vs +0.48, 4/4 pairs"),
 ("H3K27me3 2025-04-01 date level", "+1.06 vs +0.33", "+1.06 vs +0.33"),
 ("H3K27me3 balanced excess", "about +0.4 (+0.13 to +0.45 by method; 4/4 pairs positive)", "about +0.4 (+0.13 to +0.45 by method; 4/4 pairs positive)"),
 ("H3K27ac loss predicts me3 gain", "+0.47 to +0.56", "+0.47 to +0.56"),
 ("Low-acetylation ub-gain bins", "7-12-fold less acetylation still gain +0.7 to +1.0", "7-12-fold less acetylation still gain +0.7 to +1.0"),
 ("H3K27me3 domain share", "from about 34% to 29% of reads (log2 -0.24 on 3/3 dates; library-level interval -0.51 to +0.03)", "from about 34% to 29% of reads"),
 ("H3K27me3 interval (report)", "-0.51 to +0.03", "The library-level interval is -0.51 to +0.03"),
 ("H3K27me3 vs unmarked; scaled", "Against unmarked chromatin it is -0.29, and -0.20 after signal-fraction scaling", "Against unmarked chromatin -0.29; -0.20 after signal-fraction scaling"),
 ("H3K27me3 without Cre+ pair", "domains minus unmarked chromatin is -0.24", "domain minus unmarked is -0.24"),
 ("Region sets", "adult control peaks give -0.32, the 2022 peaks -0.32, P12 control peaks -0.34 and mutant-defined peaks -0.17", "-0.32 with adult control peaks, -0.32 with the 2022 peaks, -0.34 with P12 control peaks and -0.17 with mutant-defined peaks"),
 ("ESC share vs calibrated", "fell -0.58 and -0.35, while the spike-calibrated domain level changed -0.12 and +0.23", "fell -0.58 and -0.35 while the spike-calibrated level (fly reads with input correction) changed -0.12 and +0.23"),
 ("ESC fly-only", "(-0.43 and -0.08 with fly reads alone)", "The fly-only variant gives -0.43 and -0.08"),
 ("Hox H3K27me3 / ub adult / ub P12", "H3K27me3 share is unchanged (-0.07) while H2AK119ub share falls (-0.63 adult; -0.44 at P12)", "(-0.63; P12 -0.44)"),
 ("IgG enrichment", "0.94-1.48\u00d7 in every class after masking artifact pileups", "0.94-1.48\u00d7 in every class after masking artifact pileups"),
 ("Pure-background model", "(-0.004 log2)", "(-0.004)"),
 ("Signal-pool range", "-0.57 to about +1.7", "-0.57 to about +1.7"),
 ("Distance gradient end", "to -0.28 beyond 500 kb", "to -0.28 beyond 500 kb"),
 ("Map agreement", "r = 0.91-0.96", "(r 0.91-0.96)"),
 ("Intergenic map agreement", "r 0.92-0.96", "(0.92-0.96)"),
 ("IgG map r; background-fraction share", "(r -0.03), and a change in background fraction explains at most 28-44%", "(r -0.03)"),
 ("Background fraction 28-44% (report)", "at most 28-44%", "a change in background fraction at most 28-44%"),
 ("chr8 haplotype", "(\u03c1 -0.03", "(\u03c1 -0.03)"),
 ("Map-RNA own-peak refit", "-0.05 (SE 0.05)", "-0.05 (SE 0.05)"),
 ("E. coli", "+0.23 (95% CI -0.08 to +0.53) for H2AK119ub and -0.29/-0.30 for H3K27me1", "+0.23 (95% CI -0.08 to +0.53); H3K27me1 -0.29/-0.30"),
 ("Same-date duplicate SD", "(0.38 log2)", "same-date duplicate SD 0.38"),
 ("Retrospective scale range", "from -0.28 to +0.65", "to +0.65 with them"),
 ("ESC exclusion", "about a quarter of the ESC contrast at library level", "excludes about a quarter of that contrast"),
 ("RING1B raw Hox all four (report) = per-pair mean", "-0.07, -0.69, -1.29; -0.58 for 260430", "Hox -0.66"),
 ("RING1B raw domains", "(-0.42, 2/3 pairs negative)", "domains -0.42"),
 ("RING1B scaled Hox", "RING1B at Hox is -0.43 on the 260810 pairs (-0.34 on all four)", "Scaled Hox is -0.43 on the 260810 pairs"),
 ("RING1B per mutant / LOO scatter", "mut1 and mut2 (-0.27, -0.35) are of similar size to the leave-one-out control scatter (-0.25, +0.33, -0.12); mut3 (-0.65)", "per mutant -0.27 and -0.35 (similar in size to the leave-one-out control scatter -0.25, +0.33, -0.12) and -0.65 for mut3"),
 ("RING1B ub-down", "DiffBind-down sites (-0.24 scaled) are borderline", "Scaled ub-down (-0.24) is borderline"),
 ("RING1B ub-up", "+0.42 after scaling on the 260810 pairs (+0.40 on all four)", "+0.42 on the three 260810 pairs (+0.40 on all four)"),
 ("RING1B null", "(absolute values 0.09-0.19)", "control-control null of 0.19"),
 ("Lab offset in interpretation", "places a -0.28 offset on every mutant library", "spans -0.28 (lab)"),
 ("Polycomb figure RING1B panel", "Its RING1B panel uses the three 260810 pairs Cole designated; the 260430 pair is drawn as open markers and left out of the mean", "The RING1B panel shows raw shares of the three 260810 pairs (filled, bar at their mean); the 260430 pair Cole asked to ignore is drawn as open markers outside the mean"),
 ("P12 H3K27me3 weak-IP withdrawn", "Active sites and other H2AK119ub peaks rise in all four pairs", "active sites and other H2AK119ub peaks rise in all four pairs"),
]
rows, nbad = [], 0
for q, u, r in pairs:
    pu, pr = norm(u) in U, norm(r) in R
    nbad += not (pu and pr)
    rows.append((q, pu, pr, u, r))
with open(sys.argv[3], 'w', newline='', encoding='utf-8') as fh:
    w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(['quantity', 'in_README', 'in_REPORT', 'README_text', 'REPORT_text']); w.writerows(rows)
for q, pu, pr, u, r in rows:
    print(f"{'OK ' if pu and pr else 'CHK'} README={pu!s:5} REPORT={pr!s:5} {q}")
print('pairs:', len(rows), 'not found in one or both:', nbad)
