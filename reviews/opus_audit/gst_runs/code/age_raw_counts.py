# research/reviews/opus_audit/gst_runs/code/age_raw_counts.py
"""Recover raw counts for the age-contrast tables: raw = normalized / factor.
Attempt 1 used factor = mean(idxstats mapped reads) / mapped reads and was not
integral (DiffBind's library size differs slightly from idxstats). Here the
factor is the smallest positive normalized value in each column (a raw count
of 1), verified by integrality of every entry.
Checks integrality, writes scratch matrices for the R models plus a sample
sheet with run, age and genotype. Outputs (scratch): age_{ctrl,mut}_raw.tsv.gz;
results/age_samples.tsv."""
from pathlib import Path
import numpy as np, pandas as pd
HERE = Path(__file__).resolve().parents[1]
SCR = Path('/data2/codex/work/scratch/opus_audit/gst_runs')
DPA = Path('/data2/rs_256/workdir/DPA/MeCP2')
ident = pd.read_csv(HERE / 'results/identity_columns.tsv', sep='\t')
lib = pd.read_csv(HERE / 'results/bam_libsizes.tsv', sep='\t')
lib['short'] = lib.bam.map(lambda b: '_'.join(np.array(b.split('_'))[[0,1,2,5,6]]))
rows = []
for g in ['ctrl', 'mut']:
    n = pd.read_csv(DPA / f'MeCP2_{g}_adultvsyoung/MeCP2_{g}_adultvsyoung_normalized_counts.csv')
    cols = [c for c in n.columns if c.startswith(('P90', 'adult', 'P13', 'P12'))]
    idt = ident[ident.table == f'age{g}'].set_index('column')
    libsz = lib.set_index('short').loc[idt.loc[cols, 'best_bam'], 'mapped_reads_idxstats'].to_numpy()
    v = n[cols].to_numpy()
    factor = np.array([v[v[:, j] > 0, j].min() for j in range(v.shape[1])])
    raw = v / factor
    implied_lib = factor.mean() / factor  # relative library size implied by DiffBind
    print(g, 'DiffBind factor vs idxstats factor ratio range', np.round((factor / (libsz.mean() / libsz)).min(), 4), np.round((factor / (libsz.mean() / libsz)).max(), 4))
    dev = np.abs(raw - np.round(raw)).max()
    print(g, 'regions', len(n), 'max deviation from integer', dev)
    assert dev < 1e-6
    out = n[['seqnames', 'start', 'end']].copy()
    for j, c in enumerate(cols):
        out[c] = np.round(raw[:, j]).astype(int)
    out.to_csv(SCR / f'age_{g}_raw.tsv.gz', sep='\t', index=False)
    for c, b, L, F in zip(cols, idt.loc[cols, 'best_bam'], libsz, factor):
        run = b.split('_')[0]
        age = 'adult' if c.startswith(('P90', 'adult')) else 'young'
        rows.append(dict(genotype=g, column=c, bam=b, run=run, age=age, stage=b.split('_')[3], libsize=int(L),
                         reads_in_regions=int(out[c].sum()), frip=out[c].sum() / L, diffbind_factor=F))
s = pd.DataFrame(rows); print(s.to_string(index=False))
s.to_csv(HERE / 'results/age_samples.tsv', sep='\t', index=False)
print(pd.crosstab([s.genotype, s.run], s.age))
