# research/reviews/opus_audit/atac_counts/code/mate_check.py
"""Do the strongest mutant-gained ATAC peaks carry signatures of non-genomic (vector/transgene) DNA?

If extra DNA from the Math1-Cre transgene or a vector created mm10 peaks, reads there would show excess
mate-unmapped, mate-on-other-chromosome and long soft-clip fractions in mutants relative to controls at the same
peaks. Region queries on the indexed 251126 lab realignments (read-only). Peaks: the 100 lab 'up' calls with the
largest Fold, the 100 with the lowest control concentration among up calls (Conc_ctrl), 100 random non-significant
peaks (reference), and the 3 Cre-artifact windows plus chr14:2-8 Mb (background outlier in region_background.py).
"""
from pathlib import Path
import numpy as np, pandas as pd, pysam

R = Path(__file__).resolve().parents[1] / 'results'
FULL = '/data2/rs_256/hic/cool/mariner_hi-c/peaks/diffbind/ATAC_allATAC_diffbind_results_summit_appended_ap.txt'
LIBS = [f'ATAC{g}{i}' for g in ('ctrl', 'mut') for i in range(1, 7)]
def bam(l):
    d = '/data/rs_256/atac_workdir/aligned.aug10/251126_ATAC_adult' + ('_mutant' if 'mut' in l else '')
    return f'{d}/sorted_{l}_aligned_reads.bam'
d = pd.read_csv(FULL, sep='\t')
up = d[(d.FDR < .05) & (d.Fold > 0)]
rng = np.random.default_rng(7)
sets = {'top100_fold_up': up.nlargest(100, 'Fold'), 'lowest100_ctrlconc_up': up.nsmallest(100, 'Conc_ctrl'),
        'random100_notsig': d[d.FDR >= .05].sample(100, random_state=7)}
regions = [(k, r.Peak_Chr, int(r.Peak_Start) - 1, int(r.Peak_End)) for k, df in sets.items() for r in df.itertuples()]
regions += [('cre_Atoh1', 'chr6', 64725000, 64735000), ('cre_insertion', 'chr8', 49660000, 49835000),
            ('cre_haplotype_block', 'chr8', 30000000, 43000000), ('chr14_2_8Mb', 'chr14', 2000000, 8000000)]
rows = []
for l in LIBS:
    f = pysam.AlignmentFile(bam(l))
    acc = {}
    for k, c, s, e in regions:
        a = acc.setdefault(k, dict(reads=0, mate_unmapped=0, mate_other_chr=0, clip20=0))
        for r in f.fetch(c, s, e):
            if r.is_unmapped or r.is_secondary or r.is_supplementary or r.mapping_quality < 15: continue
            a['reads'] += 1
            if r.mate_is_unmapped: a['mate_unmapped'] += 1
            elif r.next_reference_id != r.reference_id: a['mate_other_chr'] += 1
            cig = r.cigartuples or []
            if any(op == 4 and n >= 20 for op, n in cig): a['clip20'] += 1
    for k, a in acc.items():
        rows.append(dict(library=l, genotype='mut' if 'mut' in l else 'ctrl', set=k, **a))
    print(l, 'done', flush=True)
t = pd.DataFrame(rows)
for c in ('mate_unmapped', 'mate_other_chr', 'clip20'):
    t[f'pct_{c}'] = 100 * t[c] / t.reads.clip(lower=1)
t.to_csv(R / 'mate_check_by_library.tsv', sep='\t', index=False)
s = t.groupby(['set', 'genotype'])[['reads', 'mate_unmapped', 'mate_other_chr', 'clip20']].sum()
for c in ('mate_unmapped', 'mate_other_chr', 'clip20'):
    s[f'pct_{c}'] = (100 * s[c] / s.reads).round(3)
s.to_csv(R / 'mate_check_summary.tsv', sep='\t')
print(s.to_string())
